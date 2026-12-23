#ifndef OPENMC_RANDOM_RAY_FLAT_SOURCE_DOMAIN_H
#define OPENMC_RANDOM_RAY_FLAT_SOURCE_DOMAIN_H

#include "openmc/cell.h"
#include "openmc/constants.h"
#include "openmc/mesh.h"
#include "openmc/openmp_interface.h"
#include "openmc/position.h"
#include "openmc/random_ray/parallel_map.h"
#include "openmc/random_ray/source_region.h"
#include "openmc/source.h"
#include <type_traits>
#include <unordered_map>
#include <unordered_set>

namespace openmc {

// Forward declarations
class MeshFilter;

// Avg. number of hits per batch to be defined as a "small" source region.
constexpr double MIN_HITS_PER_BATCH {1.5};

// Strong-source ratio threshold for the adaptive volume estimator. A source
// region is treated as having a "strong" inhomogeneous source in any group
// where the reduced source q/Sigma_t exceeds this multiple of the region's
// scalar flux, indicating a source sustained by an external or in-scatter
// contribution rather than by the local flux. Such regions are given the
// naive volume and previous-flux miss treatment. The value sits well inside
// the range over which benign problems remain untriggered while pathological
// cells are still caught.
constexpr double ADAPTIVE_VOLUME_KAPPA {4.0};

// Chronic-negativity demotion thresholds for the strict adaptive volume
// estimator. A region whose flux has gone negative (before the fixup) in at
// least max(MIN_COUNT, RATE * current_batch) batches is demoted to the naive
// volume and previous-flux miss treatment. Without this channel the
// non-negativity floor would mask the accumulated-flux sign signal that the
// adaptive demotion relies on, leaving noisy regions to be clipped every
// batch and biasing their fluxes upward. Demotion instead moves such regions
// onto an estimator that does not need clipping.
constexpr int NEGATIVE_FLUX_DEMOTION_MIN_COUNT {3};
constexpr double NEGATIVE_FLUX_DEMOTION_RATE {0.005};

// The minimum flux value to be considered non-zero when computing adjoint
// sources. Positive values below this cutoff will be treated as zero, so as to
// prevent extremely large adjoint source terms from being generated.
constexpr double ZERO_FLUX_CUTOFF {1e-22};

// The minimum macroscopic cross section value considered non-void for the
// random ray solver. Materials with any group with a cross section below this
// value will be converted to pure void.
constexpr double MINIMUM_MACRO_XS {1e-6};

// Largest MPI message, in bytes, posted when source regions are moved between
// random ray MPI ranks; larger transfers are split into several messages.
// 32 MiB makes the per-message overhead negligible and stays far below the
// limits of MPI (int counts) and of networks that cap message sizes.
constexpr size_t MAX_MPI_MESSAGE_BYTES {32 * 1024 * 1024};

// True for the members of the adaptive volume estimator family: the
// adaptive estimator, and the strict adaptive estimator, which runs the
// same machinery plus a per-batch non-negativity enforcement on the flux
// iterates.
inline bool is_adaptive_family(RandomRayVolumeEstimator e)
{
  return e == RandomRayVolumeEstimator::ADAPTIVE ||
         e == RandomRayVolumeEstimator::STRICT_ADAPTIVE;
}

//! Governs whether a source region falls within any bin of one spatial filter
//! on an angular-flux tally. Every such constraint on the domain of
//! any one angular-flux tally must be satisfied for angular flux storage to
//! be allocated for a source region.
struct AngularSpatialConstraint {
  //! Types of constraint, listed in order of increasing cost to evaluate
  enum class Kind { MATERIAL, CELL, MESH, CELL_INSTANCE };

  Kind kind;
  std::unordered_set<int32_t> materials;   //!< MATERIAL: material indices
  std::unordered_set<int32_t> cells;       //!< CELL: cell indices, any level
  const MeshFilter* mesh_filter {nullptr}; //!< MESH: the spatial mesh filter
  //! CELL_INSTANCE: (cell, instance) pairs at any level
  std::unordered_set<CellInstance, CellInstanceHash> cell_instances;
  //! CELL_INSTANCE: the cells of cell_instances, to skip computing the
  //! instance of a cell that wouldn't match
  std::unordered_set<int64_t> instance_cells;

  //! Whether a source region at the given geometry state, with the given
  //! material, is within one of the bins of this filter constraint
  bool matches(const GeometryState& gs, int material) const;
};

// Struct to hold a final-batch snapshot of the naive volume treatment,
// partitioned by mutually exclusive cause (the cause counts sum to n_naive),
// for end-of-simulation reporting. The two demote-only decisions made from the
// running accumulated flux (a strong accumulated feed and a negative
// accumulated flux) are counted with first priority, so their counts equal the
// decisions settled by the final batch. The per-batch strong-source test and
// hit-starved causes count the remainder.
struct DemotionStats {
  int64_t n_naive {0};
  int64_t n_latch {0};   // strong source, from the accumulated feed
  int64_t n_strong {0};  // strong source, from the per-batch test
  int64_t n_sign {0};    // negative accumulated flux
  int64_t n_small {0};   // hit-starved
  int64_t n_chronic {0}; // chronic negativity (strict adaptive)
  // Final-batch counts of the strict adaptive estimator's non-negativity
  // enforcement: regions whose negative batch flux was recomputed with the
  // batch volume (rescued), and regions floored at the previous iterate
  // after the rescue was insufficient or unavailable.
  int64_t n_rescued {0}; // rescued (batch volume)
  int64_t n_floored {0}; // floored (previous flux)
};

// DemotionStats is summed over MPI ranks as a flat int64_t array, so every
// member must be int64_t. The assertion conducts a basic check of the size but
// it does not guarantee that every member is int64_t.
static_assert(sizeof(DemotionStats) % sizeof(int64_t) == 0 &&
                std::has_unique_object_representations_v<DemotionStats>,
  "All fields of DemotionStats must be int64_t. Any other types must be "
  "handled separately. ");

/*
 * The FlatSourceDomain class encompasses data and methods for storing
 * scalar flux and source region for all flat source regions in a
 * random ray simulation domain.
 */

class FlatSourceDomain {
public:
  //----------------------------------------------------------------------------
  // Constructors and Destructors
  FlatSourceDomain();
  virtual ~FlatSourceDomain() = default;

  //----------------------------------------------------------------------------
  // Methods
  virtual void update_single_particle_source(SourceRegionHandle& srh);
  virtual void update_all_particle_sources();
  void compute_k_eff();
  virtual void normalize_flux_and_volumes(
    double total_active_distance_per_iteration);
  bool is_geometry_3D();

  int64_t add_source_to_scalar_flux();
  virtual void batch_reset();
  void convert_source_regions_to_tallies(int64_t start_sr_id);
  void initialize_angular_quadrature();
  void reset_tally_volumes();
  void random_ray_tally();
  virtual void accumulate_iteration_flux();
  void demotion_step();
  void output_to_vtk() const;
  void output_to_vtk_decomp() const;
  void convert_external_sources(bool use_adjoint_sources);
  void count_external_source_regions();
  void count_angular_flux_source_regions();
  bool has_angular_flux_tallies() const { return angular_mesh_ != nullptr; }
  void set_fw_adjoint_sources();
  void set_local_adjoint_sources();
  void flux_swap();
  virtual double evaluate_flux_at_point(Position r, int64_t sr, int g) const;
  double compute_fixed_source_normalization_factor() const;
  void flatten_xs();
  void transpose_scattering_matrix();
  void serialize_final_fluxes(vector<double>& flux);
  void apply_meshes();
  void apply_mesh_to_cell_instances(int32_t i_cell, int32_t mesh_idx,
    int target_material_id, const vector<int32_t>& instances,
    bool is_target_void);
  void apply_mesh_to_cell_and_children(int32_t i_cell, int32_t mesh_idx,
    int32_t target_material_id, bool is_target_void);
  SourceRegionHandle get_subdivided_source_region_handle(
    SourceRegionKey sr_key, Position r, Direction u);
  void finalize_discovered_source_regions();
  int64_t n_source_regions() const
  {
    return source_regions_.n_source_regions();
  }
  int64_t n_source_elements() const
  {
    return source_regions_.n_source_regions() * negroups_;
  }
  int64_t lookup_base_source_region_idx(const GeometryState& p) const;
  SourceRegionKey lookup_source_region_key(const GeometryState& p) const;
  int64_t lookup_mesh_bin(int64_t sr, Position r) const;
  int lookup_mesh_idx(int64_t sr) const;
  int lookup_angular_bin(Direction u) const;
  Direction angular_quadrature_direction(int a) const;
  bool tally_angular_flux_applies(const GeometryState& gs, int material) const;

  //----------------------------------------------------------------------------
  // Static Data members
  static bool volume_normalized_flux_tallies_;
  // If the user wants outputs based on the adjoint flux
  static bool adjoint_requested_;
  // If the user wants linear source gradients rescaled so the modeled source
  // stays non-negative over each source region
  static bool source_gradient_limiter_;
  // The solve currently being executed
  static RandomRaySolve solve_;
  static bool fw_cadis_local_;
  static double
    diagonal_stabilization_rho_; // Adjusts strength of diagonal stabilization
                                 // for transport corrected MGXS data
  // Number of bins for any angular tallies
  static int nangles_;

  // Static variables to store source region meshes and domains
  static std::unordered_map<int, vector<std::pair<Source::DomainType, int>>>
    mesh_domain_map_;

  static std::vector<size_t> fw_cadis_local_targets_;

  //----------------------------------------------------------------------------
  // Static data members
  // The volume estimator as configured ("auto" by default). This is set when
  // the settings are read and is never modified by the solver.
  static RandomRayVolumeEstimator volume_estimator_;
  // The concrete estimator the solver runs with, assigned at the start of
  // every random ray solve. It holds the configured value, or for "auto" the
  // estimator selected for the type of simulation being performed. All
  // solver code reads this member rather than volume_estimator_.
  static RandomRayVolumeEstimator resolved_volume_estimator_;

  //----------------------------------------------------------------------------
  // Public Data members
  double k_eff_ {1.0};              // Eigenvalue
  bool mapped_all_tallies_ {false}; // If all source regions have been visited

  int64_t n_external_source_regions_ {0}; // Total number of source regions with
                                          // non-zero external source terms
  int64_t n_angular_flux_source_regions_ {
    0}; // Total number of source regions with angular flux storage allocated

  DemotionStats final_demotion_stats_; // Final-batch snapshot of the naive
                                       // volume treatment.
  bool final_stats_valid_ {false};

  // 1D array representing source region starting offset for each OpenMC Cell
  // in model::cells
  vector<int64_t> source_region_offsets_;

  // 3D arrays stored in 1D representing values for all materials x temperature
  // points x energy groups
  int n_materials_;
  int ntemperature_;
  vector<double> sigma_t_;
  vector<double> nu_sigma_f_;
  vector<double> sigma_f_;
  vector<double> chi_;
  vector<double> kappa_fission_;

  // 4D arrays stored in 1D representing values for all materials x temperature
  // points x energy groups x energy groups
  vector<double> sigma_s_;

  // The abstract container holding all source region-specific data
  SourceRegionContainer source_regions_;

  // Parallel hash map holding all source regions discovered during
  // a single iteration. This is a threadsafe data structure that is cleaned
  // out after each iteration and stored in the "source_regions_" container.
  // It is keyed with a SourceRegionKey, which combines the base source
  // region index and the mesh bin.
  ParallelMap<SourceRegionKey, SourceRegion, SourceRegionKey::HashFunctor>
    discovered_source_regions_;

  // Map that relates a SourceRegionKey to the index at which the source
  // region can be found in the "source_regions_" container.
  std::unordered_map<SourceRegionKey, int64_t, SourceRegionKey::HashFunctor>
    source_region_map_;

  // Map that relates a SourceRegionKey to the external source index. This map
  // is used to check if there are any point sources within a subdivided source
  // region at the time it is discovered.
  std::unordered_map<SourceRegionKey, vector<int>, SourceRegionKey::HashFunctor>
    external_point_source_map_;

  // Map that relates a base source region index to the external source index.
  // This map is used to check if there are any volumetric sources within a
  // subdivided source region at the time it is discovered.
  std::unordered_map<int64_t, vector<int>> external_volumetric_source_map_;

  // Map that relates a base source region index to a mesh index. This map
  // is used to check which subdivision mesh is present in a source region.
  std::unordered_map<int64_t, int> mesh_map_;

  // If transport corrected MGXS data is being used, there may be negative
  // in-group scattering cross sections that can result in instability in MOC
  // and random ray if used naively. This flag enables a stabilization
  // technique.
  bool is_transport_stabilization_needed_ {false};

protected:
  //----------------------------------------------------------------------------
  // Methods
  void apply_external_source_to_source_region(
    int src_idx, SourceRegionHandle& srh);
  void apply_external_source_to_cell_instances(int32_t i_cell, int src_idx,
    int target_material_id, const vector<int32_t>& instances);
  void apply_external_source_to_cell_and_children(
    int32_t i_cell, int src_idx, int32_t target_material_id);
  virtual void set_flux_to_flux_plus_source(
    int64_t sr, double volume, bool batch_volume, int g);
  void set_flux_to_source(int64_t sr, int g);
  virtual void set_flux_to_old_flux(int64_t sr, int g);
  virtual double flux_additive_term(int64_t sr, int g, bool batch_volume) const;
  double angular_flux_additive_term(int64_t sr, int g, bool batch_volume) const;
  double stabilized_flux(int64_t sr, int g, double phi_new) const;
  void shift_angular_flux(int64_t sr, int g, double delta);
  void rescue_angular_flux(int64_t sr, int g, double scale);

  //! Adaptive-estimator "strong source" test. Returns true if, in any group,
  //! the region's reduced source q/Sigma_t is negative (with a non-negative
  //! previous-iteration flux) or exceeds ADAPTIVE_VOLUME_KAPPA times the
  //! (non-negative) previous-iteration scalar flux. The ratio condition is
  //! only checked when include_ratio is set, which callers do only during
  //! the inactive batches. The test is shared by the flat volume switch
  //! (add_source_to_scalar_flux) and the linear gradient fallback
  //! (update_single_neutron_source), with the region's per-group
  //! reduced-source and previous-flux arrays passed directly.
  bool region_has_strong_source(const float* reduced_source,
    const double* flux_old, bool include_ratio) const;

  //----------------------------------------------------------------------------
  // Private data members
  int negroups_; // Number of energy groups in simulation
  const UnitSpherePointset* angular_mesh_ {nullptr};
  vector<double> angular_mesh_rotation_;

  vector<bool> tally_is_angular_;
  //! Spatial constraints of the angular flux tallies, one per unique filter
  vector<AngularSpatialConstraint> angular_constraints_;
  //! Vector giving, for each angular tally, a vector of the constraint indices
  //! corresponding to its spatial filters. Each entry lists, cheapest to
  //! evaluate first, the indices in angular_constraints_ of these spatial
  //! constraints. A source region will need angular flux storage if it
  //! satisfies every constraint of at least one entry. Duplicate or
  //! overlapping entries are removed for simplification. Empty if there are
  //! no angular flux tallies, or if tally_angular_flux_everywhere_ is set.
  vector<vector<int>> angular_tally_constraint_indices_;
  //! Whether angular flux tallying is active but without a spatial filter
  bool tally_angular_flux_everywhere_ {false};

  double
    simulation_volume_; // Total physical volume of the simulation domain, as
                        // defined by the 3D box of the random ray source

  double
    fission_rate_; // The system's fission rate (per cm^3), in eigenvalue mode

  // Volumes for each tally and bin/score combination. This intermediate data
  // structure is used when tallying quantities that must be normalized by
  // volume (i.e., flux). The vector is index by tally index, while the inner 2D
  // tensor is indexed by bin index and score index in a similar manner to the
  // results tensor in the Tally class, though without the third dimension, as
  // SUM and SUM_SQ do not need to be tracked.
  vector<tensor::Tensor<double>> tally_volumes_;

}; // class FlatSourceDomain

//============================================================================
//! Non-member functions
//============================================================================

// Returns the inputted value in big endian byte ordering. If the system is
// little endian, the byte ordering is flipped. If the system is big endian,
// the inputted value is returned as is. This function is necessary as
// .vtk binary files use big endian byte ordering.
template<typename T>
T convert_to_big_endian(T in)
{
  // 4 byte integer
  uint32_t test = 1;

  // 1 byte pointer to first byte of test integer
  uint8_t* ptr = reinterpret_cast<uint8_t*>(&test);

  // If the first byte of test is 0, then the system is big endian. In this
  // case, we don't have to do anything as .vtk files are big endian
  if (*ptr == 0)
    return in;

  // Otherwise, the system is in little endian, so we need to flip the
  // endianness
  uint8_t* orig = reinterpret_cast<uint8_t*>(&in);
  uint8_t swapper[sizeof(T)];
  for (int i = 0; i < sizeof(T); i++) {
    swapper[i] = orig[sizeof(T) - i - 1];
  }
  T out = *reinterpret_cast<T*>(&swapper);
  return out;
}

} // namespace openmc

#endif // OPENMC_RANDOM_RAY_FLAT_SOURCE_DOMAIN_H
