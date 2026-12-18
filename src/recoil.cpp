#include "openmc/recoil.h"

#include <algorithm> // for clamp, lower_bound, max, min
#include <cassert>
#include <cmath>  // for asinh, cbrt, exp, log, sqrt
#include <limits> // for numeric_limits

#include <fmt/core.h>

#include "openmc/atomic_mass.h"
#include "openmc/constants.h"
#include "openmc/distribution_multi.h"
#include "openmc/error.h"
#include "openmc/math_functions.h"
#include "openmc/message_passing.h"
#include "openmc/nuclide.h"
#include "openmc/physics.h"
#include "openmc/random_dist.h"
#include "openmc/random_lcg.h"
#include "openmc/reaction.h"
#include "openmc/settings.h"

namespace openmc {
namespace recoil {

namespace {

//==============================================================================
// Constants
//
// Equation, section, and table numbers in this file refer to the manuscript
// cited in recoil.h.
//==============================================================================

//! Conversion from angstroms to femtometers
constexpr double ANGSTROM_TO_FM = 1.0e5;

//! Coulomb constant e^2/(4 pi epsilon_0) = alpha hbar c in [eV fm], derived
//! from OpenMC's CODATA 2018 constants
//! (https://physics.nist.gov/cuu/Constants/archive2018.html)
constexpr double COULOMB_EV_FM =
  PLANCK_C * ANGSTROM_TO_FM / (2.0 * PI * FINE_STRUCTURE);

//! Number of intervals in the cumulative distribution that the light-ion
//! sampler tabulates and inverts (Sec. 2.3.1)
//!
//! Sixty-four intervals reproduce the finely resolved model distribution within
//! 0.009 in cumulative probability (Sec. 2.3.2) while keeping the work per
//! sample fixed.
constexpr int N_TABLE = 64;

//! Fitted coefficients of the light-ion energy distribution (Table 1)
constexpr double LIGHT_ION_R0 =
  1.4316396961335198; //!< radius coefficient [fm], Eq. (15)
constexpr double LIGHT_ION_G =
  0.45709435780153407; //!< Coulomb exponent scale, Eq. (16)
constexpr double LIGHT_ION_NU =
  1.12661746211371; //!< remaining-energy exponent, Eq. (13)

//! Fitted coefficients \f$c_0\f$ to \f$c_4\f$ of the pre-equilibrium fraction,
//! Eq. (18) (Table 1)
constexpr double PRECOMPOUND_C[] = {
  -8.42909, 4.89255, 9.85086, -7.85305, 5.69894};

//! Incident-energy scale \f$E_0\f$ of the pre-equilibrium fraction, Eq. (18),
//! in [eV]
constexpr double PRECOMPOUND_ENERGY_SCALE = 10.0e6;

//! Fitted multiplier \f$s_a\f$ on the Kalbach slope, Eq. (17) (Table 1). Named
//! levels and other two-body channels are sampled isotropically instead
//! (Sec. 2.2.3).
constexpr double KALBACH_SLOPE_SCALE = 0.99102;

//! Nuclear numbers of a neutron
constexpr NuclearNumbers NEUTRON_NUMBERS {0, 1};

//! Maximum attempts to sample an additional neutron within the energy budget
//! (Sec. 2.2.4)
//!
//! Evaluated inclusive neutron spectra can put appreciable probability in the
//! part of the marginal that is infeasible after another neutron has already
//! been drawn. A high bound makes exhaustion negligible without changing the
//! common-case cost, since feasible candidates are still accepted immediately.
constexpr int MAX_BUDGET_TRIES = 1000;

//==============================================================================
// Momentum helpers. Energies are in eV, masses in eV/c^2, and momenta in eV/c,
// so that p = sqrt(2 m E) for a massive particle and p = E/c for a photon.
//==============================================================================

//! Momentum of a massive particle from its kinetic energy and direction
//!
//! \param[in] mass  Particle mass in [eV/c^2]
//! \param[in] E     Kinetic energy in [eV]
//! \param[in] u     Direction of motion
//! \return Momentum in [eV/c], or zero if \p mass or \p E is not positive
Direction momentum_from_energy(double mass, double E, Direction u)
{
  if (mass <= 0.0 || E <= 0.0)
    return {};
  return std::sqrt(2.0 * mass * E) * u;
}

//! Momentum of a neutron in [eV/c]
//!
//! \param[in] E  Kinetic energy in [eV]
//! \param[in] u  Direction of motion
Direction neutron_momentum(double E, Direction u)
{
  return momentum_from_energy(MASS_NEUTRON_EV, E, u);
}

//==============================================================================
// Masses
//==============================================================================

//! Nuclear mass less \f$A\f$ mass units, in [eV]
//!
//! Q values are built from these rather than from the masses themselves. A
//! W-184 channel differences four numbers of order 1.7e11 eV to reach one of
//! order 1e6, and a double carries about sixteen digits, so the direct
//! subtraction returns a Q good to only ten. The mass numbers cancel
//! identically, so working in excesses of order 1e7 eV recovers five digits.
//!
//! \param[in] za  Charge and mass number
//! \return Mass excess, or zero if the mass is not tabulated
double mass_excess_ev(NuclearNumbers za)
{
  double m = nuclear_mass_ev(za);
  return m <= 0.0 ? 0.0 : m - za.A * AMU_EV;
}

//! Inertial mass of a nuclide or light ion in [eV/c^2]
//!
//! The tabulated nuclear mass, or \f$A\f$ atomic mass units when it is absent.
//! The fallback is suitable for kinematics; mass-derived Q values use
//! nuclear_mass_ev() directly and fail if it returns zero.
//!
//! \param[in] za  Charge and mass number
double inertial_mass_ev(NuclearNumbers za)
{
  double mass = nuclear_mass_ev(za);
  return mass > 0.0 ? mass : za.A * AMU_EV;
}

//==============================================================================
// Exit-channel bookkeeping
//==============================================================================

//! Particle type of a nuclide or light ion, using the neutron and proton types
//! for A = 1
//!
//! \param[in] za  Charge and mass number
ParticleType ion_type(NuclearNumbers za)
{
  if (za.Z == 0 && za.A == 1)
    return ParticleType::neutron();
  if (za.Z == 1 && za.A == 1)
    return ParticleType::proton();
  return ParticleType {za.Z, za.A, 0};
}

//! Particles emitted in an exit channel, stored in a fixed-capacity list
//!
//! The light ions are always included. The neutrons are included only when
//! requested, as a mass-derived Q value needs every emitted particle.
struct ProductList {
  static constexpr int MAX = 16;
  NuclearNumbers za[MAX];
  int size {0};

  explicit ProductList(const ExitChannel& e, bool include_neutrons = false)
  {
    if (include_neutrons)
      add(NEUTRON_NUMBERS, e.neutron);
    add({1, 1}, e.proton);
    add({1, 2}, e.deuteron);
    add({1, 3}, e.triton);
    add({2, 3}, e.he3);
    add({2, 4}, e.alpha);
  }

  void add(NuclearNumbers value, int count)
  {
    assert(count >= 0 && count <= MAX - size);
    for (int i = 0; i < count; ++i)
      za[size++] = value;
  }

  span<NuclearNumbers> to_span()
  {
    return {za, static_cast<std::size_t>(size)};
  }
};

//==============================================================================
// Kalbach-Mann angular distribution
//
// The emitted ion direction uses the same functional form as evaluated MF=6
// LANG=2 data, Eq. (17),
//
//     f(mu) = a/(2 sinh a) [cosh(a mu) + r sinh(a mu)],
//
// with the slope a = s_a a_K88 from Kalbach's 1988 systematics and the
// pre-equilibrium fraction r from the fitted logistic model of Eq. (18) in
// kalbach_precompound_fraction() (Sec. 2.3.1).
//==============================================================================

//! Kalbach's liquid-drop separation energy in [MeV]
//!
//! Energy needed to separate \p emitted from \p compound, leaving \p residual.
//! For the entrance channel, the emitted particle is the neutron and the
//! residual is the target. The liquid-drop coefficients and emitted-particle
//! binding correction are from C. Kalbach, Phys. Rev. C 37, 2350 (1988),
//! https://doi.org/10.1103/PhysRevC.37.2350.
//!
//! \param[in] compound  Charge and mass number of the compound nucleus
//! \param[in] residual  Charge and mass number of the nucleus left behind
//! \param[in] emitted   Charge and mass number of the separated particle
double kalbach_separation_energy(
  NuclearNumbers compound, NuclearNumbers residual, NuclearNumbers emitted)
{
  double A_c = compound.A;
  double Z_c = compound.Z;
  double N_c = compound.A - compound.Z;
  double A_r = residual.A;
  double Z_r = residual.Z;
  double N_r = residual.A - residual.Z;

  // Binding energy of the emitted particle from the CODATA bare-particle
  // masses in atomic_mass.h, converted to MeV.
  double emitted_mass = nuclear_mass(emitted.Z, emitted.A);
  double binding_energy =
    emitted_mass > 0.0
      ? (emitted.Z * MASS_PROTON + (emitted.A - emitted.Z) * MASS_NEUTRON -
          emitted_mass) *
          AMU_EV / 1.0e6
      : 0.0;

  return 15.68 * (A_c - A_r) -
         28.07 *
           ((N_c - Z_c) * (N_c - Z_c) / A_c - (N_r - Z_r) * (N_r - Z_r) / A_r) -
         18.56 * (std::pow(A_c, 2.0 / 3.0) - std::pow(A_r, 2.0 / 3.0)) +
         33.22 * ((N_c - Z_c) * (N_c - Z_c) / std::pow(A_c, 4.0 / 3.0) -
                   (N_r - Z_r) * (N_r - Z_r) / std::pow(A_r, 4.0 / 3.0)) -
         0.717 * (Z_c * Z_c / std::cbrt(A_c) - Z_r * Z_r / std::cbrt(A_r)) +
         1.211 * (Z_c * Z_c / A_c - Z_r * Z_r / A_r) - binding_energy;
}

//! Pre-equilibrium fraction \f$r\f$ of the Kalbach-Mann distribution (Eq. 18)
//!
//! \f[ \ln\frac{r}{1-r} = c_0 + c_1 x
//!       + c_2\ln\!\left(1 + \frac{E_\text{in}}{E_0}\right)
//!       + c_3 A_D^{-1/3} + c_4\frac{N_D - Z_D}{A_D} , \f]
//!
//! where \f$x = E/E_{\max}^\text{shape}\f$ and \f$E_0 = 10\f$ MeV.
//!
//! \param[in] E_cm          Emitted ion center-of-mass energy in [eV]
//! \param[in] E_max_shape   Shape endpoint \f$E_{\max}^\text{shape}\f$ in [eV]
//! \param[in] E_in          Incident neutron energy in [eV]
//! \param[in] daughter      Charge and mass number of the daughter nucleus
double kalbach_precompound_fraction(
  double E_cm, double E_max_shape, double E_in, NuclearNumbers daughter)
{
  if (daughter.A <= 0)
    return 0.0;
  double x = E_cm / std::max(E_max_shape, 1.0);
  x = std::clamp(x, 0.0, 1.0);
  double a_third = std::pow(daughter.A, -1.0 / 3.0);
  double excess = (daughter.A - 2.0 * daughter.Z) / daughter.A;
  const double* c = PRECOMPOUND_C;
  double logit = c[0] + c[1] * x +
                 c[2] * std::log1p(E_in / PRECOMPOUND_ENERGY_SCALE) +
                 c[3] * a_third + c[4] * excess;
  logit = std::clamp(logit, -60.0, 60.0);
  return 1.0 / (1.0 + std::exp(-logit));
}

//! Sample \f$f(\mu) \propto \cosh(a\mu) + r\sinh(a\mu)\f$ (Eq. 17) exactly
//!
//! \param[in] slope  Kalbach slope \f$a\f$
//! \param[in] r      Pre-equilibrium fraction, in [0, 1]
//! \param[in] seed   Pseudorandom number seed pointer
//! \return Cosine of the center-of-mass emission angle
double sample_kalbach_mu(double slope, double r, uint64_t* seed)
{
  if (slope <= 1.0e-8)
    return uniform_distribution(-1.0, 1.0, seed);

  // Eq. (17) is the mixture r e^{a mu} + (1 - r) cosh(a mu), whose components
  // have the same normalization, 2 sinh(a) / a. Select a component with
  // probability r and invert its cumulative distribution exactly.

  double xi = prn(seed);
  if (prn(seed) < r) {
    // forward component proportional to exp(a mu)
    double exp_neg_2a = slope < 350.0 ? std::exp(-2.0 * slope) : 0.0;
    double mu = 1.0 + std::log(xi + (1.0 - xi) * exp_neg_2a) / slope;
    return std::clamp(mu, -1.0, 1.0);
  } else {
    // symmetric component proportional to cosh(a mu)
    double t = (2.0 * xi - 1.0) * std::sinh(slope);
    double mu = std::asinh(t) / slope;
    return std::clamp(mu, -1.0, 1.0);
  }
}

//==============================================================================
// Emission bookkeeping for one collision
//==============================================================================

//! State \f$i\f$ of the sequential construction (Sec. 2.1)
//!
//! The system that remains after the first \f$i\f$ products have been emitted.
//! Emitting a particle removes its momentum and mass, adds its laboratory
//! kinetic energy to energy_emitted, and lowers the internal energy, which must
//! remain nonnegative (Eq. 3).
struct EmissionState {
  Direction momentum {};         //!< laboratory momentum P_i [eV/c]
  double mass {0.0};             //!< mass M_i [eV/c^2]
  double energy_available {0.0}; //!< internal energy U_i [eV]
  double energy_emitted {0.0};   //!< sum of product lab kinetic energies [eV]
  NuclearNumbers za {};          //!< charge and mass number of state i
};

//! Light ion held until the event is complete and its products can be banked
struct SampledIon {
  ParticleType type;
  Direction direction;
  double energy;
};

//! Allowed negative internal energy from roundoff in [eV]
//!
//! Two-body channels need a tolerance: their final internal energy is zero in
//! exact arithmetic, and roundoff makes it negative about half the time. With
//! energy budgets of at most hundreds of MeV, roundoff in Eq. (3) is orders of
//! magnitude below this value, which is itself physically negligible.
constexpr double U_ROUNDOFF = 1.0e-3;

//! Recompute the internal energy \f$U_i\f$ of the remaining state (Eq. 3)
//!
//! \f[ U_i = E_\text{in} + Q - \sum_{j=1}^{i} E_j
//!           - \frac{|\mathbf P_i|^2}{2M_i} \f]
//!
//! The last term is the kinetic energy of the remaining system's
//! center-of-mass motion, which it must retain, so a negative \f$U_i\f$
//! identifies an impossible partial or completed event.
//!
//! \param[in,out] state  Remaining state, whose internal energy is updated
//! \param[in] budget     Energy budget \f$E_\text{in} + Q\f$ in [eV]
//! \return false if \f$U_i\f$ is negative beyond roundoff, in which case
//!         \p state is unchanged
bool update_internal_energy(EmissionState& state, double budget)
{
  assert(state.mass > 0.0);
  double u = budget - state.energy_emitted -
             state.momentum.dot(state.momentum) / (2.0 * state.mass);
  if (u < -U_ROUNDOFF)
    return false;
  state.energy_available = std::max(0.0, u);
  return true;
}

} // namespace

//==============================================================================
// Shared kinematic relations; see recoil.h
//==============================================================================

double nuclear_mass_ev(NuclearNumbers za)
{
  return nuclear_mass(za.Z, za.A) * AMU_EV;
}

std::optional<double> mass_difference_q(
  NuclearNumbers target, span<const NuclearNumbers> emitted)
{
  // Work with mass excesses to avoid cancellation; see mass_excess_ev(). The
  // mass numbers cancel because A_T + 1 = A_R + sum A_j.
  NuclearNumbers residual {target.Z, target.A + 1};
  double exit_excess = 0.0;
  for (auto product : emitted) {
    residual -= product;
    if (nuclear_mass_ev(product) <= 0.0)
      return std::nullopt;
    exit_excess += mass_excess_ev(product);
  }
  if (!target.is_valid() || !residual.is_valid())
    return std::nullopt;
  if (nuclear_mass_ev(target) <= 0.0 || nuclear_mass_ev(residual) <= 0.0)
    return std::nullopt;

  return mass_excess_ev(target) + mass_excess_ev(NEUTRON_NUMBERS) -
         mass_excess_ev(residual) - exit_excess;
}

namespace {

//! Add the light ion of a supported residual breakup to an exit channel
//!
//! LR=22, 28, 32, 33, and 34 add a single alpha, proton, deuteron, triton, or
//! helion (ENDF-102, Table 9). Breakup is supported only for inelastic
//! scattering (MT=51-91) whose only processed product is the neutron
//! (Sec. 2.2.2).
//!
//! \param[in] nuc     Target nuclide
//! \param[in] rx      Reaction with a breakup flag
//! \param[in,out] e   Exit channel, which receives the light ion
//! \return false, with a warning, if the breakup is unsupported
bool add_breakup_ion(const Nuclide& nuc, const Reaction& rx, ExitChannel& e)
{
  bool single_ion = true;
  switch (rx.breakup_flag_) {
  case 22:
    e.alpha = 1;
    break;
  case 28:
    e.proton = 1;
    break;
  case 32:
    e.deuteron = 1;
    break;
  case 33:
    e.triton = 1;
    break;
  case 34:
    e.he3 = 1;
    break;
  default:
    single_ion = false;
  }
  if (!single_ion || rx.mt_ < N_N1 || rx.mt_ > N_NC ||
      rx.products_.size() != 1 || !rx.products_[0].particle_.is_neutron()) {
    if (mpi::master) {
      warning(fmt::format("Recoil production is disabled for {} MT={} "
                          "because residual breakup LR={} is unsupported.",
        nuc.name_, rx.mt_, rx.breakup_flag_));
    }
    return false;
  }
  return true;
}

//! Select the Q value of a reaction (Sec. 2.1.1)
//!
//! Elastic scattering uses zero. Discrete levels with an intact residual use
//! \f$Q_I\f$, which includes the target and residual excitations. All other
//! reactions use the evaluated \f$Q_M\f$, which already includes \f$E_T^*\f$
//! (Brown et al.), or, when it is absent, the mass-derived Q plus \f$E_T^*\f$.
//! If neither is available, \f$Q_I\f$ is used, except for residual breakup,
//! for which \f$Q_I\f$ describes only the formation of the excited
//! intermediate nucleus.
//!
//! \param[in] nuc         Target nuclide
//! \param[in] rx          Reaction
//! \param[in] breakup     Whether the residual breaks up
//! \param[in] products    Every particle emitted, including neutrons
//! \param[in] excitation  Target excitation \f$E_T^*\f$ in [eV]
//! \return Q in [eV], or no value, with a warning where appropriate, if
//!         recoil production must be disabled for the reaction
std::optional<double> select_q_value(const Nuclide& nuc, const Reaction& rx,
  bool breakup, span<const NuclearNumbers> products, double excitation)
{
  if (rx.mt_ == ELASTIC)
    return 0.0;
  bool evaluated_q = !std::isnan(rx.q_mass_difference_);
  auto q_available = evaluated_q
                       ? rx.q_mass_difference_
                       : mass_difference_q({nuc.Z_, nuc.A_}, products);
  if (!evaluated_q && q_available)
    *q_available += excitation;
  if (breakup)
    return q_available;
  if (!is_discrete_level(rx.mt_))
    return q_available.value_or(rx.q_reaction_);

  // Q_I should not exceed the Q available for a ground-state residual. A small
  // excess is treated as roundoff with an evaluated Q_M, or as a mass-table
  // difference with a mass-derived Q, and the available Q is used. A larger
  // excess disables recoil production for the reaction.
  if (!q_available || rx.q_reaction_ <= *q_available)
    return rx.q_reaction_;
  constexpr double Q_ROUNDING_TOLERANCE = 1.0;      // [eV]
  constexpr double Q_MASS_TABLE_TOLERANCE = 0.25e6; // [eV]
  double tolerance =
    evaluated_q ? Q_ROUNDING_TOLERANCE : Q_MASS_TABLE_TOLERANCE;
  if (rx.q_reaction_ <= *q_available + tolerance)
    return *q_available;
  if (mpi::master) {
    warning(fmt::format(
      "Recoil production is disabled for {} MT={} because its evaluated "
      "Q value ({:.6g} MeV) exceeds the {} available "
      "Q value ({:.6g} MeV) by more than {:.3g} MeV.",
      nuc.name_, rx.mt_, rx.q_reaction_ / 1.0e6,
      evaluated_q ? "evaluated mass-difference" : "mass-derived",
      *q_available / 1.0e6, tolerance / 1.0e6));
  }
  return std::nullopt;
}

} // namespace

void initialize_reaction(const Nuclide& nuc, Reaction& rx)
{
  rx.recoil_ = {};
  auto emitted = reaction_exit_channel(rx.mt_);
  if (!emitted)
    return;

  // Residual breakup after inelastic scattering (Sec. 2.2.2). LR=31 indicates
  // photon emission only, so the residual stays intact.
  bool breakup = rx.breakup_flag_ > 0 && rx.breakup_flag_ != 31;
  if (breakup && !add_breakup_ion(nuc, rx, *emitted))
    return;

  ProductList products {*emitted, true};
  NuclearNumbers residual {nuc.Z_, nuc.A_ + 1};
  for (auto product : products.to_span())
    residual -= product;
  // A residual nucleus must have at least one proton; a Z = 0 residual (e.g.,
  // a neutron left by H-2 MT=28) would otherwise be banked as a transportable
  // particle, and Z = 0, A = 0 (e.g., B-10 MT=113) leaves no residual nucleus.
  if (!residual.is_valid() || residual.Z == 0) {
    if (!rx.redundant_ && mpi::master) {
      warning(fmt::format(
        "Recoil production is disabled for {} MT={} because the exit channel "
        "leaves no residual nucleus (Z={}, A={}).",
        nuc.name_, rx.mt_, residual.Z, residual.A));
    }
    return;
  }
  // The breakup boost needs both daughter masses, even when an evaluated Q_M
  // supplies the energy release.
  if (breakup && nuclear_mass_ev(residual) <= 0.0)
    return;

  double excitation =
    std::isnan(nuc.excitation_energy_) ? 0.0 : nuc.excitation_energy_;
  auto q = select_q_value(nuc, rx, breakup, products.to_span(), excitation);
  if (!q)
    return;

  // Two-body final ion emission (Secs. 2.2.2 and 2.2.3): residual breakup into
  // ground-state daughters, named discrete charged-particle levels, and any
  // non-continuum channel whose intact residual has no bound or gamma-decaying
  // excited states (H1, H2, H3, He3, He4, He6, He8, and Be9; TUNL evaluations:
  // Tilley et al., Nucl. Phys. A 474 (1987) 1; 541 (1992) 1; 708 (2002) 3; and
  // 745 (2004) 155). Li6 is excluded because its 3.563 MeV 0+ (T=1) state is
  // forbidden from alpha+d breakup and decays by gamma emission. The
  // breakup_flag_ <= 0 condition also excludes LR=31.
  bool ground_state_only =
    (residual.Z == 1 && residual.A <= 3) ||
    (residual.Z == 2 && (residual.A == 3 || residual.A == 4 ||
                          residual.A == 6 || residual.A == 8)) ||
    (residual.Z == 4 && residual.A == 9);
  bool continuum = rx.mt_ == N_PC || rx.mt_ == N_DC || rx.mt_ == N_TC ||
                   rx.mt_ == N_3HEC || rx.mt_ == N_AC;
  bool no_photons = std::none_of(rx.products_.begin(), rx.products_.end(),
    [](const auto& product) { return product.particle_.is_photon(); });

  rx.recoil_.supported = true;
  rx.recoil_.two_body_breakup = breakup;
  rx.recoil_.two_body_charged =
    breakup || is_discrete_charged_level(rx.mt_) ||
    (ground_state_only && rx.breakup_flag_ <= 0 && no_photons && !continuum);
  rx.recoil_.emitted = *emitted;
  rx.recoil_.residual = ion_type(residual);
  rx.recoil_.q_value = *q;
  rx.recoil_.target_excitation = excitation;

  // Continuum charged-particle reactions (MT=649, 699, 749, 799, and 849)
  // leave the residual above the last discrete level, so reserve the minimum
  // residual excitation E*_R,min = Q_M - Q_I when sampling the ion
  // (Sec. 2.3.1). Both Q values include E_T^*.
  if (continuum && !std::isnan(rx.q_mass_difference_)) {
    double minimum = rx.q_mass_difference_ - rx.q_reaction_;
    if (minimum >= 0.0) {
      rx.recoil_.minimum_excitation = minimum;
    } else if (mpi::master) {
      warning(
        fmt::format("Negative continuum residual excitation for {} MT={}; "
                    "using zero minimum excitation.",
          nuc.name_, rx.mt_));
    }
  }
}

double final_state_internal_energy(double E_in, double m_final, double q)
{
  // Eq. (4), using |p_in|^2 / (2 M_0) = E_in m_n / M_0
  if (m_final <= 0.0)
    return E_in + q;
  return E_in + q - E_in * MASS_NEUTRON_EV / m_final;
}

double two_body_endpoint(double u, double m_b, double m_d)
{
  // Eq. (6)
  if (u <= 0.0 || m_b <= 0.0 || m_d <= 0.0)
    return 0.0;
  return u * m_d / (m_b + m_d);
}

double internal_energy_after_emission(
  double u, double e_cm, double m_b, double m_d)
{
  // Eq. (7)
  if (m_d <= 0.0)
    return u;
  return u - e_cm * (1.0 + m_b / m_d);
}

double shape_endpoint(double E_in, NuclearNumbers target, NuclearNumbers ion,
  double target_excitation)
{
  auto q = mass_difference_q(target, span<const NuclearNumbers> {&ion, 1});
  if (!q)
    return 0.0;
  NuclearNumbers daughter {target.Z - ion.Z, target.A + 1 - ion.A};
  double m_b = nuclear_mass_ev(ion);
  double m_d = nuclear_mass_ev(daughter);
  double u =
    final_state_internal_energy(E_in, m_b + m_d, *q + target_excitation);
  return two_body_endpoint(u, m_b, m_d);
}

//==============================================================================
// Public helpers
//==============================================================================

double kalbach_slope(
  double E_in, double E_cm, NuclearNumbers emitted, NuclearNumbers target)
{
  NuclearNumbers compound {target.Z, target.A + 1};
  NuclearNumbers recoil = compound - emitted;
  if (!recoil.is_valid())
    return 0.0;

  // Kalbach (1988), in MeV. The entrance and exit channel energies are
  // e_a = eps_a + S_a and e_b = eps_b + S_b, where eps_a and eps_b are the
  // kinetic energies of relative motion and S_a and S_b are the separation
  // energies. Then
  //
  //   a = 0.04 X_1 + 1.8e-6 X_1^3 + 6.7e-7 m X_3^4,
  //   X_1 = min(e_a, 130) e_b / e_a,  X_3 = min(e_a, 41) e_b / e_a,
  //
  // where m = 2 for an emitted alpha particle and 1 otherwise.
  double epsilon_a = E_in * target.A / (target.A + 1.0) / 1.0e6;
  double epsilon_b = E_cm * (recoil.A + emitted.A) / (recoil.A * 1.0e6);
  double e_a =
    epsilon_a + kalbach_separation_energy(compound, target, NEUTRON_NUMBERS);
  double e_b = epsilon_b + kalbach_separation_energy(compound, recoil, emitted);
  if (e_a <= 0.0 || e_b <= 0.0)
    return 0.0;

  double r_1 = std::min(e_a, 130.0);
  double r_3 = std::min(e_a, 41.0);
  double x_1 = r_1 * e_b / e_a;
  double x_3 = r_3 * e_b / e_a;
  double m = (emitted.Z == 2 && emitted.A == 4) ? 2.0 : 1.0;
  return std::max(0.0,
    0.04 * x_1 + 1.8e-6 * x_1 * x_1 * x_1 + 6.7e-7 * m * x_3 * x_3 * x_3 * x_3);
}

namespace {

//! Sample the center-of-mass energy of an emitted light ion
//!
//! The energy is sampled from the surrogate of Eq. (13),
//!
//! \f[ f(E) \propto E\,T_C(E)
//!     \left(1 - \frac{E}{E_{\max}^\text{shape}}\right)^{\nu} , \qquad
//!     0 < E < E_{\max}^\text{event} , \f]
//!
//! with the Coulomb factor of Eq. (16),
//!
//! \f[ T_C(E) = \left\{1 + \exp\bigl(2\pi g\,[\eta(E) - \eta(V_C)]\bigr)
//!     \right\}^{-1} , \f]
//!
//! the Sommerfeld parameter of Eq. (14), and the barrier of Eq. (15),
//!
//! \f[ \eta(E) = \alpha Z_b Z_D \sqrt{\frac{m_\text{red} c^2}{2E}} , \qquad
//!     V_C = \frac{\alpha\hbar c\, Z_b Z_D}{r_0 (A_b^{1/3} + A_D^{1/3})} . \f]
//!
//! \f$T_C\f$ is a WKB-inspired empirical factor that equals one half at the
//! barrier and suppresses emission below it; for a neutral particle,
//! \f$T_C = 1\f$. The coefficients \f$r_0\f$, \f$g\f$, and \f$\nu\f$ are fitted
//! to evaluated charged-particle spectra (Sec. 2.3.2). The logarithm of
//! \f$f\f$ is evaluated on a fixed 64-interval grid over
//! \f$[0, E_{\max}^\text{event}]\f$, and the resulting cumulative
//! distribution is inverted (Sec. 2.3.1).
//!
//! \param[in] E_max_shape  Shape endpoint \f$E_{\max}^\text{shape}\f$ in [eV];
//!                         see shape_endpoint()
//! \param[in] E_max_event  Largest energy \f$E_{\max}^\text{event}\f$ available
//!                         to the ion in this event in [eV]; the spectrum is
//!                         truncated at this energy and renormalized
//! \param[in] emitted      Charge and mass number of the emitted ion
//! \param[in] daughter     Charge and mass number of the daughter nucleus
//! \param[in] seed         Pseudorandom number seed pointer
double sample_light_ion_energy(double E_max_shape, double E_max_event,
  NuclearNumbers emitted, NuclearNumbers daughter, uint64_t* seed)
{
  if (E_max_shape <= 0.0 || E_max_event <= 0.0)
    return 0.0;
  if (E_max_event > E_max_shape)
    E_max_event = E_max_shape;

  // Compute the parts of the Coulomb factor T_C of Eq. (16) that do not depend
  // on E: the barrier V_C of Eq. (15) and the coefficient of the Sommerfeld
  // parameter of Eq. (14), eta(E) = eta_coefficient / sqrt(E). The A u fallback
  // of inertial_mass_ev() suffices for an unlisted mass, which enters only
  // through the square root of the reduced mass.
  bool charged = emitted.Z > 0 && daughter.Z > 0;
  double eta_coefficient = 0.0;
  double eta_barrier = 0.0;
  if (charged) {
    double radius =
      LIGHT_ION_R0 * (std::cbrt(emitted.A) + std::cbrt(daughter.A));
    double barrier = COULOMB_EV_FM * emitted.Z * daughter.Z / radius;
    double m_b = inertial_mass_ev(emitted);
    double m_d = inertial_mass_ev(daughter);
    double m_reduced = m_b * m_d / (m_b + m_d);
    // FINE_STRUCTURE is the *inverse* fine-structure constant in OpenMC
    eta_coefficient =
      emitted.Z * daughter.Z / FINE_STRUCTURE * std::sqrt(0.5 * m_reduced);
    eta_barrier = eta_coefficient / std::sqrt(std::max(barrier, 1.0));
  }

  // The energy is sampled by inverting a tabulated cumulative distribution:
  //
  //   1. Evaluate ln f(E) of Eq. (13) at N_TABLE + 1 equally spaced nodes
  //      E_i = i dE on [0, E_max_event]. Because the grid ends at E_max_event,
  //      the spectrum is truncated there and renormalized automatically.
  //   2. Exponentiate relative to the largest value, so that f_i is in [0, 1].
  //   3. Integrate with the trapezoid rule to form the cumulative distribution.
  //   4. Draw a value of the cumulative distribution and find the interval
  //      that contains it.
  //   5. Invert the cumulative distribution within that interval, where f is
  //      linear between the nodes.
  //
  // The work is the same however peaked the spectrum is.

  // Step 1. Logarithms are used because the spectrum far below the barrier
  // spans hundreds of decades and would underflow. The endpoints E = 0 and,
  // when E_max_event = E_max_shape, E = E_max_shape have zero density.
  double f[N_TABLE + 1];
  double log_peak = -std::numeric_limits<double>::infinity();
  const double dE = E_max_event / N_TABLE;
  for (int i = 0; i <= N_TABLE; ++i) {
    double E = dE * i;
    if (E <= 0.0 || E >= E_max_shape) {
      f[i] = -std::numeric_limits<double>::infinity();
      continue;
    }
    f[i] = std::log(E) + LIGHT_ION_NU * std::log1p(-E / E_max_shape);
    if (charged) {
      // ln T_C is -ln(1 + e^arg), written as -[max(arg, 0) + ln(1 + e^-|arg|)]
      // so that e^arg is never evaluated for a large positive argument. The
      // exponent diverges as E -> 0 and must not be clamped: an artificial
      // floor would flatten the sub-barrier spectrum.
      double arg =
        LIGHT_ION_G * 2.0 * PI * (eta_coefficient / std::sqrt(E) - eta_barrier);
      f[i] -= std::max(arg, 0.0) + std::log1p(std::exp(-std::abs(arg)));
    }
    log_peak = std::max(log_peak, f[i]);
  }

  // Step 2. Subtracting the largest log density before exponentiating maps
  // f_i to [0, 1], with f_i = 1 at the peak and f_i = 0 at the endpoints. The
  // interior nodes lie inside (0, E_max_shape), so log_peak is finite.
  for (int i = 0; i <= N_TABLE; ++i)
    f[i] = std::exp(f[i] - log_peak);

  // Step 3. Cumulative distribution by the trapezoid rule; it is not
  // normalized, so cdf[N_TABLE] is the total
  double cdf[N_TABLE + 1];
  cdf[0] = 0.0;
  for (int i = 1; i <= N_TABLE; ++i) {
    cdf[i] = cdf[i - 1] + 0.5 * (f[i - 1] + f[i]) * dE;
  }

  // Step 4. Draw xi uniformly on [0, total) and find the interval k with
  // cdf[k] <= xi < cdf[k + 1]
  double xi = prn(seed) * cdf[N_TABLE];
  int k = static_cast<int>(std::lower_bound(cdf, cdf + N_TABLE + 1, xi) - cdf);
  k = std::clamp(k - 1, 0, N_TABLE - 1);

  // Step 5. Within interval k, the density is f(E_k + d) = f_k + s d with slope
  // s = (f_{k+1} - f_k) / dE, so the probability accumulated up to offset d is
  // f_k d + s d^2 / 2. Setting this equal to the remaining probability
  // r = xi - cdf[k] and solving the quadratic for d gives
  //
  //   d = 2 r / (f_k + sqrt(f_k^2 + 2 s r)),
  //
  // This form avoids the textbook (-f_k + sqrt(...)) / s, which divides by s
  // and loses precision when the interval is nearly flat.
  double r = xi - cdf[k];
  double slope = (f[k + 1] - f[k]) / dE;
  double disc = std::max(f[k] * f[k] + 2.0 * slope * r, 0.0);
  double denom = f[k] + std::sqrt(disc);
  double d = (denom > 0.0) ? 2.0 * r / denom : 0.0;

  return std::clamp(dE * k + d, 0.0, E_max_event);
}

//! Mass \f$M_i\f$ of the remaining system (Sec. 2.1)
//!
//! The sum of the ground-state nuclear masses of the products it still
//! contains: the residual, \p n_neutrons neutrons, and the light ions in
//! \p ions when they are constructed by the statistical light-ion model.
//!
//! \param[in] recoil      Residual nucleus
//! \param[in] n_neutrons  Number of neutrons not yet emitted
//! \param[in] ions        Light ions not yet emitted
//! \return Mass in [eV/c^2]
double remaining_system_mass(
  ParticleType recoil, int n_neutrons, const ProductList& ions)
{
  double mass =
    inertial_mass_ev({recoil.atomic_number(), recoil.mass_number()}) +
    n_neutrons * MASS_NEUTRON_EV;
  if (settings::recoil.light_ion_model == RecoilLightIonModel::statistical) {
    for (int i = 0; i < ions.size; ++i)
      mass += inertial_mass_ev(ions.za[i]);
  }
  return mass;
}

//! Create a secondary particle from its laboratory momentum, with energy
//! \f$|\mathbf p|^2/2m\f$ (Eq. 2)
//!
//! Nothing is banked if \p weight or the momentum is zero.
//!
//! \param[in,out] p    Colliding neutron, which receives the secondary
//! \param[in] weight   Weight of the secondary particle
//! \param[in] momentum Laboratory momentum in [eV/c]
//! \param[in] mass     Particle mass in [eV/c^2]
//! \param[in] type     Particle type
void bank_product(Particle& p, double weight, Direction momentum, double mass,
  ParticleType type)
{
  if (weight <= 0.0 || type.is_transportable())
    return;

  double p2 = momentum.dot(momentum);
  if (p2 <= 0.0)
    return;
  p.create_secondary(weight, momentum / std::sqrt(p2), p2 / (2.0 * mass), type);
}

//! Construct the light ions of an exit channel (Secs. 2.1 and 2.3)
//!
//! Each ion is emitted in turn from the rest frame of the remaining state. For
//! a two-body channel, the ion receives \f$E_{\max}^\text{event}\f$ from
//! Eq. (6) and an isotropic direction (Sec. 2.2.3). Otherwise its energy is
//! sampled from the surrogate spectrum truncated at
//! \f$E_{\max}^\text{event}\f$, and its direction from the Kalbach-Mann
//! distribution of Eq. (17). The ion momentum is boosted to the laboratory
//! frame with Eq. (8), and \p state is updated with Eq. (7).
//!
//! \param[in,out] p      Colliding neutron, which supplies the random numbers
//! \param[in] nuc        Target nuclide
//! \param[in] rx         Sampled reaction
//! \param[in] E_in       Incident neutron energy in [eV]
//! \param[in] u_in       Incident neutron direction
//! \param[in,out] ions   Ions to emit, shuffled into a random emission order
//! \param[in,out] state  Remaining state, updated after each emission
//! \param[out] sampled   Constructed ions, at most ProductList::MAX
//! \param[out] n_sampled Number of constructed ions
//! \return false if an ion cannot be emitted within the energy budget, in
//!         which case the caller discards the event
bool construct_light_ions(Particle& p, const Nuclide& nuc, const Reaction& rx,
  double E_in, Direction u_in, ProductList& ions, EmissionState& state,
  SampledIon* sampled, int& n_sampled)
{
  n_sampled = 0;
  if (ions.size == 0)
    return true;
  assert(state.mass > 0.0);
  if (state.energy_available <= 0.0)
    return false;

  uint64_t* seed = p.current_seed();

  // Emission order affects which ion sees the larger budget; randomize it so
  // that no ion is systematically favored.
  fisher_yates_shuffle(ions.to_span(), seed);

  for (int i = 0; i < ions.size; ++i) {
    NuclearNumbers b = ions.za[i];
    double m_b = inertial_mass_ev(b);
    NuclearNumbers d = state.za - b;
    double m_d = state.mass - m_b;
    assert(m_b > 0.0);
    assert(m_d > 0.0);
    assert(d.is_valid());

    // Event limit E_max^event: Eq. (6) with the internal energy of this event,
    // less any minimum residual excitation
    double E_max_event = two_body_endpoint(
      state.energy_available - rx.recoil_.minimum_excitation, m_b, m_d);
    if (E_max_event <= 0.0)
      return false;

    double E_cm, mu;
    if (rx.recoil_.two_body_charged && i == ions.size - 1) {
      // Two-body kinematics fixes the final ion energy (Secs. 2.2.2 and 2.2.3).
      // Kalbach's systematics describe continuum pre-equilibrium emission, so
      // with no evaluated angular distribution the direction is isotropic.
      E_cm = E_max_event;
      mu = uniform_distribution(-1.0, 1.0, seed);
    } else {
      // Shape endpoint E_max^shape: Eq. (6) for the channel that emits this ion
      // alone (Sec. 2.3.1). It is normally the larger; raise it to the event
      // limit when it is smaller, for example because a mass is missing.
      double E_max_shape =
        std::max(E_max_event, shape_endpoint(E_in, {nuc.Z_, nuc.A_}, b,
                                rx.recoil_.target_excitation));

      // Sample the ion energy from the surrogate spectrum of Eq. (13), which
      // has the shape set by E_max^shape and is truncated at E_max^event
      E_cm = sample_light_ion_energy(E_max_shape, E_max_event, b, d, seed);
      if (E_cm <= 0.0)
        return false;

      // Sample the emission cosine from the Kalbach-Mann distribution of
      // Eq. (17), with the fitted slope a = s_a a_K88 and the pre-equilibrium
      // fraction r of Eq. (18)
      double slope =
        KALBACH_SLOPE_SCALE * kalbach_slope(E_in, E_cm, b, {nuc.Z_, nuc.A_});
      double r = kalbach_precompound_fraction(E_cm, E_max_shape, E_in, d);
      mu = sample_kalbach_mu(slope, r, seed);
    }
    Direction u_cm = rotate_angle(u_in, mu, nullptr, seed);

    // Galilean boost from the rest frame of state i to the laboratory, Eq. (8)
    Direction v_parent = state.momentum / state.mass;
    Direction p_lab = m_b * v_parent + momentum_from_energy(m_b, E_cm, u_cm);
    double p2 = p_lab.dot(p_lab);
    if (p2 <= 0.0)
      return false;
    double E_lab = p2 / (2.0 * m_b);

    sampled[n_sampled++] = {ion_type(b), p_lab / std::sqrt(p2), E_lab};

    state.momentum -= p_lab;
    state.mass = m_d;
    state.za = d;
    state.energy_emitted += E_lab;
    // Eq. (7). E_cm does not exceed the endpoint, so a negative result can
    // only come from roundoff.
    state.energy_available =
      internal_energy_after_emission(state.energy_available, E_cm, m_b, m_d);
    if (state.energy_available < 0.0)
      state.energy_available = 0.0;
  }
  return true;
}

//! Total momentum and energy of photons sampled for recoil production
struct PhotonEmission {
  Direction momentum {};
  double energy {0.0};
};

//! Scale capture-photon energies to close the energy balance (Sec. 2.2.5)
//!
//! Independently sampled photons do not generally conserve energy, so all
//! photon energies and momenta are multiplied by a common factor
//! \f$\lambda\f$ that leaves no unassigned energy, the root of Eq. (11),
//!
//! \f[ E_\text{in} + Q - \lambda S
//!     - \frac{|\mathbf p_\text{in} - \lambda\mathbf P_\gamma|^2}{2M_R}
//!     = 0 . \f]
//!
//! The scaling preserves the sampled multiplicity and directions. These
//! photons determine only the recoil momentum; transported photons are sampled
//! separately.
//!
//! \param[in,out] emission  Total photon momentum \f$\mathbf P_\gamma\f$ and
//!                          energy \f$S\f$, scaled in place
//! \param[in] p_in          Incident neutron momentum in [eV/c]
//! \param[in] mass          Residual mass \f$M_R\f$ in [eV/c^2]
//! \param[in] budget        Energy budget \f$E_\text{in} + Q\f$ in [eV]
void constrain_photon_emission(
  PhotonEmission& emission, Direction p_in, double mass, double budget)
{
  if (emission.energy <= 0.0 || mass <= 0.0 || budget <= 0.0)
    return;

  // Solve lambda^2 |P|^2/(2m) + lambda (S - p.P/m) + |p|^2/(2m) - budget = 0
  double a = emission.momentum.dot(emission.momentum) / (2.0 * mass);
  double b = emission.energy - p_in.dot(emission.momentum) / mass;
  double c = p_in.dot(p_in) / (2.0 * mass) - budget;

  double lambda;
  if (a > 0.0) {
    // The quadratic coefficient is of order the recoil energy and the linear
    // one of order the total photon energy, so the textbook root formula loses
    // essentially all of its significant digits here. Use the factored form.
    double disc = std::max(b * b - 4.0 * a * c, 0.0);
    double q = -0.5 * (b + std::copysign(std::sqrt(disc), b));
    lambda = (q != 0.0) ? c / q : 0.0;
  } else {
    lambda = (b > 0.0) ? -c / b : 0.0;
  }

  if (lambda <= 0.0)
    return;
  emission.momentum *= lambda;
  emission.energy *= lambda;
}

//! Sample capture photons for the recoil reconstruction (Sec. 2.2.5)
//!
//! Each photon product's yield \f$y\f$ is rounded stochastically to
//! \f$\lfloor y\rfloor\f$ or \f$\lfloor y\rfloor + 1\f$, and the photon
//! energies and directions are sampled independently.
//!
//! \param[in] rx    Radiative capture reaction
//! \param[in] E_in  Incident neutron energy in [eV]
//! \param[in] u_in  Incident neutron direction
//! \param[in] seed  Pseudorandom number seed pointer
//! \return Total momentum \f$\mathbf P_\gamma\f$ and energy \f$S\f$ of the
//!         sampled photons
PhotonEmission sample_photon_emission(
  const Reaction& rx, double E_in, Direction u_in, uint64_t* seed)
{
  PhotonEmission emission;
  for (const auto& product : rx.products_) {
    if (!product.particle_.is_photon())
      continue;

    double y = (*product.yield_)(E_in);
    if (y <= 0.0)
      continue;

    int n = static_cast<int>(y);
    if (prn(seed) < y - n)
      ++n;

    for (int i = 0; i < n; ++i) {
      double E_gamma;
      double mu_gamma;
      product.sample(E_in, E_gamma, mu_gamma, seed);
      Direction u_gamma = rotate_angle(u_in, mu_gamma, nullptr, seed);
      if (E_gamma <= 0.0)
        continue;
      emission.momentum += E_gamma * u_gamma;
      emission.energy += E_gamma;
    }
  }
  return emission;
}

//! Bank the final state of an event, after constructing any light ions
//!
//! Either every product of the exit channel is banked or none is. The
//! residual's identity assumes that a particular set of particles left, so
//! banking it without one of them would give it a mass, charge, and momentum
//! inconsistent with its identity.
//!
//! \param[in,out] p      Colliding neutron, which supplies the random numbers
//!                       and receives the secondaries
//! \param[in] nuc        Target nuclide
//! \param[in] rx         Sampled reaction
//! \param[in] weight     Weight of the secondary particles
//! \param[in] E_in       Incident neutron energy in [eV]
//! \param[in] u_in       Incident neutron direction
//! \param[in,out] ions   Light ions not yet emitted
//! \param[in,out] state  Remaining state after the neutrons and photons
//! \param[in] recoil     Residual nucleus
//! \param[in] budget     Energy budget \f$E_\text{in} + Q\f$ in [eV]
void bank_final_state(Particle& p, const Nuclide& nuc, const Reaction& rx,
  double weight, double E_in, Direction u_in, ProductList& ions,
  EmissionState& state, ParticleType recoil, double budget)
{
  SampledIon sampled[ProductList::MAX];
  int n_sampled = 0;

  if (ions.size > 0 &&
      settings::recoil.light_ion_model == RecoilLightIonModel::statistical) {
    // If the exit channel cannot be completed, bank nothing
    if (!construct_light_ions(
          p, nuc, rx, E_in, u_in, ions, state, sampled, n_sampled))
      return;
  }

  // Check Eq. (3) for the completed event
  if (!update_internal_energy(state, budget))
    return;

  if (settings::recoil.emitted_ions) {
    for (int i = 0; i < n_sampled; ++i) {
      p.create_secondary(
        weight, sampled[i].direction, sampled[i].energy, sampled[i].type);
    }
  }
  bank_product(p, weight, state.momentum, state.mass, recoil);
}

} // namespace

//==============================================================================
// Entry points
//==============================================================================

void from_elastic(Particle& p, const Nuclide& nuc, double E_in, Direction u_in,
  double E_out, Direction u_out)
{
  // Eq. (10): the recoil receives the momentum transfer q = p_in - p_out and
  // the energy |q|^2 / (2 M_T) of a target initially at rest. Sampled target
  // motion affects q through the outgoing neutron, but the recoil energy is
  // still Eq. (10) rather than the moving target's change in energy
  // (Sec. 2.2.1). M_T is the AWR-based mass used to sample the neutron.
  Direction p_recoil =
    neutron_momentum(E_in, u_in) - neutron_momentum(E_out, u_out);
  bank_product(p, p.wgt(), p_recoil, nuc.awr_ * MASS_NEUTRON_EV,
    ion_type({nuc.Z_, nuc.A_}));
}

void from_inelastic(Particle& p, const Nuclide& nuc, const Reaction& rx,
  double wgt, double E_in, Direction u_in, double E_out, Direction u_out,
  double yield)
{
  if (!rx.recoil_.supported)
    return;
  const auto& emitted = rx.recoil_.emitted;
  double q = rx.recoil_.q_value;
  ParticleType recoil = rx.recoil_.residual;
  ProductList ions {emitted};

  // Residual breakup (Sec. 2.2.2) uses the general construction below. The
  // transported neutron is the first emitted particle, so the ion pair is
  // state 1, and construct_light_ions() treats the breakup as a two-body
  // emission. It is constructed only for a single emitted neutron and with the
  // statistical light-ion model.
  if (rx.recoil_.two_body_breakup &&
      (yield != 1.0 ||
        settings::recoil.light_ion_model != RecoilLightIonModel::statistical))
    return;

  // State 1: the system that remains after the transported neutron is emitted
  double budget = E_in + q;
  EmissionState state;
  state.momentum =
    neutron_momentum(E_in, u_in) - neutron_momentum(E_out, u_out);
  state.za = {nuc.Z_, nuc.A_}; // compound nucleus less the neutron
  state.energy_emitted = E_out;

  // With one neutron and no ions, the residual is the exact momentum
  // complement of the transported neutron, which must not be altered, so the
  // energy budget is not checked (Sec. 2.1). Its mass is the evaluation's
  // target AWR, with which the neutron was sampled, as in elastic scattering.
  if (emitted.neutron == 1 && ions.size == 0) {
    bank_product(p, wgt, state.momentum, nuc.awr_ * MASS_NEUTRON_EV, recoil);
    return;
  }

  // Additional neutrons (Sec. 2.2.4). For an integer yield,
  // inelastic_scatter() banks identical copies of the transported neutron,
  // which would give the residual unphysically correlated momenta. For the
  // recoil reconstruction only, the other neutrons are sampled independently
  // from the same distribution. Their number comes from the exit channel, so
  // that the nucleon inventory matches the residual and Q.
  int n_extra = std::max(0, emitted.neutron - 1);

  // The mass of state 1 is the sum of the ground-state masses of the products
  // it still contains (Sec. 2.1).
  state.mass = remaining_system_mass(recoil, n_extra, ions);
  if (!update_internal_energy(state, budget)) {
    // The transported neutron left U_1 < 0. It must not be altered, so no
    // residual is created (Sec. 2.1).
    return;
  }

  // Resample each additional neutron until U_i >= 0, up to MAX_BUDGET_TRIES
  // attempts
  for (int i = 0; i < n_extra; ++i) {
    bool accepted = false;
    for (int attempt = 0; attempt < MAX_BUDGET_TRIES; ++attempt) {
      double E_extra;
      Direction u_extra;
      sample_inelastic_neutron(
        nuc, rx, E_in, u_in, p.current_seed(), E_extra, u_extra);
      EmissionState trial = state;
      trial.momentum -= neutron_momentum(E_extra, u_extra);
      trial.mass -= MASS_NEUTRON_EV;
      trial.za -= NEUTRON_NUMBERS;
      trial.energy_emitted += E_extra;
      if (update_internal_energy(trial, budget)) {
        state = trial;
        accepted = true;
        break;
      }
    }
    if (!accepted) {
      // The residual's identity requires this neutron, so bank nothing rather
      // than a partial event
      return;
    }
  }

  bank_final_state(p, nuc, rx, wgt, E_in, u_in, ions, state, recoil, budget);
}

void from_absorption(Particle& p, const Nuclide& nuc, const Reaction& rx,
  double weight, double E_in, Direction u_in)
{
  if (weight <= 0.0 || !rx.recoil_.supported)
    return;

  const auto& emitted = rx.recoil_.emitted;
  double q = rx.recoil_.q_value;
  ParticleType recoil = rx.recoil_.residual;

  ProductList ions {emitted};

  EmissionState state;
  state.momentum = neutron_momentum(E_in, u_in);
  state.za = {nuc.Z_, nuc.A_ + 1};

  state.mass = remaining_system_mass(recoil, 0, ions);

  double budget = E_in + q;

  // Radiative capture (Sec. 2.2.5): sample photons from the inclusive photon
  // products and scale them to close the energy balance, Eq. (11)
  if (rx.mt_ == N_GAMMA) {
    PhotonEmission emission =
      sample_photon_emission(rx, E_in, u_in, p.current_seed());
    constrain_photon_emission(emission, state.momentum, state.mass, budget);
    state.momentum -= emission.momentum;
    state.energy_emitted += emission.energy;
  }

  if (!update_internal_energy(state, budget)) {
    return;
  }

  bank_final_state(p, nuc, rx, weight, E_in, u_in, ions, state, recoil, budget);
}

} // namespace recoil
} // namespace openmc
