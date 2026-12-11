#include "openmc/random_ray/linear_source_domain.h"

#include <algorithm>

#include "openmc/cell.h"
#include "openmc/geometry.h"
#include "openmc/material.h"
#include "openmc/message_passing.h"
#include "openmc/mgxs_interface.h"
#include "openmc/output.h"
#include "openmc/plot.h"
#include "openmc/random_ray/random_ray.h"
#include "openmc/simulation.h"
#include "openmc/tallies/filter.h"
#include "openmc/tallies/tally.h"
#include "openmc/tallies/tally_scoring.h"
#include "openmc/timer.h"

namespace openmc {

//==============================================================================
// LinearSourceDomain implementation
//==============================================================================

void LinearSourceDomain::batch_reset()
{
  FlatSourceDomain::batch_reset();
#pragma omp parallel for
  for (int64_t sr = 0; sr < n_source_regions(); sr++) {
    source_regions_.mom_matrix(sr) = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  }
#pragma omp parallel for
  for (int64_t se = 0; se < n_source_elements(); se++) {
    source_regions_.flux_moments_new(se) = {0.0, 0.0, 0.0};
  }
}

void LinearSourceDomain::update_single_particle_source(SourceRegionHandle& srh)
{
  // Reset all source regions to zero (important for void regions)
  for (int g = 0; g < negroups_; g++) {
    srh.source(g) = 0.0;
  }

  // Add scattering + fission source
  int material = srh.material();
  int temp = srh.temperature_idx();
  double density_mult = srh.density_mult();
  if (material != MATERIAL_VOID) {
    double inverse_k_eff = 1.0 / k_eff_;
    MomentMatrix invM = srh.mom_matrix().inverse();

    for (int g_out = 0; g_out < negroups_; g_out++) {
      double sigma_t =
        sigma_t_[(material * ntemperature_ + temp) * negroups_ + g_out] *
        density_mult;

      double scatter_flat = 0.0f;
      double fission_flat = 0.0f;
      MomentArray scatter_linear = {0.0, 0.0, 0.0};
      MomentArray fission_linear = {0.0, 0.0, 0.0};

      for (int g_in = 0; g_in < negroups_; g_in++) {
        // Handles for the flat and linear components of the flux
        double flux_flat = srh.scalar_flux_old(g_in);
        MomentArray flux_linear = srh.flux_moments_old(g_in);

        // Handles for cross sections
        double sigma_s =
          sigma_s_[((material * ntemperature_ + temp) * negroups_ + g_out) *
                     negroups_ +
                   g_in] *
          density_mult;
        double nu_sigma_f =
          nu_sigma_f_[(material * ntemperature_ + temp) * negroups_ + g_in] *
          density_mult;
        double chi =
          chi_[(material * ntemperature_ + temp) * negroups_ + g_out];

        // Compute source terms for flat and linear components of the flux
        scatter_flat += sigma_s * flux_flat;
        scatter_linear += sigma_s * flux_linear;
        if (data::mg.particle_type_.is_neutron() &&
            settings::create_fission_neutrons) {
          fission_flat += nu_sigma_f * flux_flat * chi;
          fission_linear += nu_sigma_f * flux_linear * chi;
        }
      }

      // Compute the flat source term
      srh.source(g_out) =
        (scatter_flat + fission_flat * inverse_k_eff) / sigma_t;

      // Compute the linear source terms. In the first 10 iterations when the
      // centroids and spatial moments are not well known, we will leave the
      // source gradients as zero so as to avoid causing any numerical
      // instability. If a negative source is encountered, this region must be
      // very small/noisy or have poorly developed spatial moments, so we zero
      // the source gradients (effectively making this a flat source region
      // temporarily), so as to improve stability.
      if (simulation::current_batch > 10 && srh.source(g_out) >= 0.0) {
        srh.source_gradients(g_out) =
          invM * ((scatter_linear + fission_linear * inverse_k_eff) / sigma_t);
      } else {
        srh.source_gradients(g_out) = {0.0, 0.0, 0.0};
      }
    }
  }

  // Add external source if in fixed source mode
  if (settings::run_mode == RunMode::FIXED_SOURCE) {
    for (int g = 0; g < negroups_; g++) {
      srh.source(g) += srh.external_source(g);
    }
  }

  // Under the adaptive volume estimator, demoted regions also fall back to a
  // flat source representation, extending the flat-source fallback already
  // applied to hit-starved (small) regions so that demotion is uniform in
  // effect. For strong-source regions the reduced source greatly exceeds the
  // scalar flux, so the flat-source cancellation must be exact, while the
  // gradient terms attenuate segments against the local rather than the flat
  // source, introducing per-iteration noise at the gradient scale that the
  // volume choice cannot cancel. The same reasoning applies to regions
  // demoted from the accumulated flux (converged_negative > 0). A negative
  // accumulated flux means the fitted gradients carry no meaningful shape
  // information, and a latched strong feed is the gradient-scale noise
  // hazard the strong-source fallback above exists for.
  if (is_adaptive_family(resolved_volume_estimator_) &&
      material != MATERIAL_VOID &&
      (srh.converged_negative() > 0 ||
        region_has_strong_source(&srh.source(0), &srh.scalar_flux_old(0),
          simulation::current_batch <= settings::n_inactive))) {
    for (int g = 0; g < negroups_; g++) {
      srh.source_gradients(g) = {0.0, 0.0, 0.0};
    }
  }

  // If enabled by the user, limit the source gradients so the modeled local
  // source q(r) = q_flat + (r - centroid) . q_gradient stays non-negative
  // over the region's bounding box as sampled by the ray segment endpoints.
  // The linear term is lowest at the box corner each gradient component
  // points away from, so its minimum is the sum, over the three axes, of the
  // gradient component times the offset from the centroid to that face.
  // Once the region's extreme points along each axis have been sampled the
  // box contains the region, and the modeled source is non-negative
  // throughout it whenever the flat source covers the dip. When it does not,
  // the gradient is scaled by their ratio, which preserves the region's mean
  // emission, since the linear term integrates to zero over the region;
  // gradients that pass are left untouched. A non-positive flat source
  // leaves no shape to keep, so its cap is zero and its gradient is scaled
  // away. A region with no sampled box yet carries no gradient to limit.
  if (source_gradient_limiter_ && material != MATERIAL_VOID &&
      srh.extent().min.x <= srh.extent().max.x) {
    // Offsets from the centroid to the box faces. The centroid is the
    // length-weighted mean of segment midpoints, all of which lie in the
    // box, so lo <= 0 <= hi and the dip below is non-negative.
    const BoundingBox& extent = srh.extent();
    Position lo = extent.min - srh.centroid();
    Position hi = extent.max - srh.centroid();
    for (int g = 0; g < negroups_; g++) {
      MomentArray& gradient = srh.source_gradients(g);
      double cap = std::max<double>(srh.source(g), 0.0);
      double dip = std::max(-gradient.x * lo.x, -gradient.x * hi.x) +
                   std::max(-gradient.y * lo.y, -gradient.y * hi.y) +
                   std::max(-gradient.z * lo.z, -gradient.z * hi.z);
      if (dip > cap) {
        gradient *= cap / dip;
      }
    }
  }
}

void LinearSourceDomain::normalize_flux_and_volumes(
  double total_active_distance_per_iteration)
{
  double normalization_factor = 1.0 / total_active_distance_per_iteration;
  double volume_normalization_factor =
    1.0 / (total_active_distance_per_iteration * simulation::current_batch);

// Normalize flux to total distance travelled by all rays this iteration
#pragma omp parallel for
  for (int64_t se = 0; se < n_source_elements(); se++) {
    source_regions_.scalar_flux_new(se) *= normalization_factor;
    source_regions_.flux_moments_new(se) *= normalization_factor;
  }

// Normalize angular flux in the same way
#pragma omp parallel for
  for (int64_t sea = 0; sea < source_regions_.n_source_angular_elements();
       sea++) {
    source_regions_.angular_flux_new(sea) *= normalization_factor;
  }

// Accumulate cell-wise ray length tallies collected this iteration, then
// update the simulation-averaged cell-wise volume estimates
#pragma omp parallel for
  for (int64_t sr = 0; sr < n_source_regions(); sr++) {
    // Offset of this batch's track centroid from the accumulated centroid
    // the transport sweep evaluated the linear source against (the value
    // held here before this batch is folded in). The flux update uses it to
    // add back the source as actually sampled by this batch's tracks (see
    // flux_additive_term). Regions with no prior accumulated volume used
    // per-segment midpoints in place of a centroid, for which the batch
    // offset is identically zero.
    if (source_regions_.volume_t(sr) > 0.0 &&
        source_regions_.volume(sr) > 0.0) {
      source_regions_.centroid_offset(sr) =
        source_regions_.centroid_iteration(sr) *
          (1.0 / source_regions_.volume(sr)) -
        source_regions_.centroid(sr);
    } else {
      source_regions_.centroid_offset(sr) = {0.0, 0.0, 0.0};
    }
    source_regions_.centroid_t(sr) += source_regions_.centroid_iteration(sr);
    source_regions_.mom_matrix_t(sr) += source_regions_.mom_matrix(sr);
    source_regions_.volume_t(sr) += source_regions_.volume(sr);
    source_regions_.volume_sq_t(sr) += source_regions_.volume_sq(sr);
    source_regions_.volume_naive(sr) =
      source_regions_.volume(sr) * normalization_factor;
    source_regions_.volume(sr) =
      source_regions_.volume_t(sr) * volume_normalization_factor;
    source_regions_.volume_sq(sr) =
      source_regions_.volume_sq_t(sr) / source_regions_.volume_t(sr);
    if (source_regions_.volume_t(sr) > 0.0) {
      double inv_volume = 1.0 / source_regions_.volume_t(sr);
      source_regions_.centroid(sr) = source_regions_.centroid_t(sr);
      source_regions_.centroid(sr) *= inv_volume;
      source_regions_.mom_matrix(sr) = source_regions_.mom_matrix_t(sr);
      source_regions_.mom_matrix(sr) *= inv_volume;
    }
  }
}

// A material region updated with its own batch (naive) volume adds back,
// on top of its flat source, the gradient part of the source that the
// batch's rays actually integrated. The sweep evaluates the linear source
// against the accumulated centroid, but the batch's tracks average it at
// their own centroid, so the mean emission the tracks sampled is the flat
// source plus the gradient dotted with the batch centroid offset. Including
// that term makes the naive-volume update an exact per-batch track
// identity, in which the flux estimate is the track-length average of the
// angular flux and so inherits its sign. Omitting it leaves gradient-scale
// noise in the flux with no flat-source counterpart, which in
// near-cancellation regions (scattering ratio near one) can exceed the flux
// itself and ignite self-sustaining negativity.
//
// A region updated with the simulation-averaged volume keeps the original
// form with no added term. Each batch's centroid scatters about the
// accumulated centroid it feeds, so the omitted term has no persistent
// sign and its contribution to the accumulated flux shrinks with the
// number of batches, while the original form samples the residual between
// the angular flux and the linear source model, whose noise is smaller
// than the direct form's wherever the model tracks the field. Each volume
// treatment is thus paired with the update form that is exact or better
// for it. Void regions have no gradient term and take the flat source
// treatment.
double LinearSourceDomain::flux_additive_term(
  int64_t sr, int g, bool batch_volume) const
{
  double term = FlatSourceDomain::flux_additive_term(sr, g, batch_volume);
  if (batch_volume && source_regions_.material(sr) != MATERIAL_VOID) {
    term += source_regions_.source_gradients(sr, g).dot(
      source_regions_.centroid_offset(sr));
  }
  return term;
}

void LinearSourceDomain::set_flux_to_flux_plus_source(
  int64_t sr, double volume, bool batch_volume, int g)
{
  int material = source_regions_.material(sr);
  if (material == MATERIAL_VOID) {
    FlatSourceDomain::set_flux_to_flux_plus_source(sr, volume, batch_volume, g);
  } else {
    source_regions_.scalar_flux_new(sr, g) /= volume;
    source_regions_.scalar_flux_new(sr, g) +=
      flux_additive_term(sr, g, batch_volume);
    if (source_regions_.needs_angular_flux(sr)) {
      double flux_addition = angular_flux_additive_term(sr, g, batch_volume);
      for (int a = 0; a < source_regions_.nangles(); a++) {
        source_regions_.angular_flux_new(sr, g, a) /= volume;
        source_regions_.angular_flux_new(sr, g, a) += flux_addition;
      }
    }
  }
  // If a source region is small, then the moments are likely noisy, so we zero
  // them. This is reasonable, given that small regions can get by with a flat
  // source approximation anyhow.
  if (source_regions_.is_small(sr)) {
    source_regions_.flux_moments_new(sr, g) = {0.0, 0.0, 0.0};
  } else {
    source_regions_.flux_moments_new(sr, g) *= (1.0 / volume);
  }
}

void LinearSourceDomain::set_flux_to_old_flux(int64_t sr, int g)
{
  source_regions_.scalar_flux_new(sr, g) =
    source_regions_.scalar_flux_old(sr, g);
  source_regions_.flux_moments_new(sr, g) =
    source_regions_.flux_moments_old(sr, g);

  if (source_regions_.needs_angular_flux(sr)) {
    // To minimize memory use, we don't store the previous iteration's
    // angular fluxes. Recognizing that this case only occurs in the few
    // percent or less of source regions missed during an iteration, we
    // approximate the angular flux by dividing the scalar flux estimate
    // evenly across all angles.
    double isotropic_flux =
      source_regions_.scalar_flux_new(sr, g) / source_regions_.nangles();
    for (int a = 0; a < source_regions_.nangles(); a++) {
      source_regions_.angular_flux_new(sr, g, a) = isotropic_flux;
    }
  }
}

void LinearSourceDomain::accumulate_iteration_flux()
{
  // Accumulate scalar flux
  FlatSourceDomain::accumulate_iteration_flux();

  // Accumulate scalar flux moments
#pragma omp parallel for
  for (int64_t se = 0; se < n_source_elements(); se++) {
    source_regions_.flux_moments_t(se) += source_regions_.flux_moments_new(se);
  }
}

double LinearSourceDomain::evaluate_flux_at_point(
  Position r, int64_t sr, int g) const
{
  double phi_flat = FlatSourceDomain::evaluate_flux_at_point(r, sr, g);

  Position local_r = r - source_regions_.centroid(sr);
  MomentArray phi_linear = source_regions_.flux_moments_t(sr, g);

  MomentMatrix invM = source_regions_.mom_matrix(sr).inverse();
  MomentArray phi_solved = invM * phi_linear;

  return phi_flat + phi_solved.dot(local_r);
}

} // namespace openmc
