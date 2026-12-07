//! \file recoil.h
//! \brief Production of recoil nuclei and emitted light ions

#ifndef OPENMC_RECOIL_H
#define OPENMC_RECOIL_H

#include <optional>

#include "openmc/nuclide.h"
#include "openmc/particle.h"
#include "openmc/particle_data.h"
#include "openmc/position.h"
#include "openmc/reaction.h"

namespace openmc {

//==============================================================================
//! Recoil (primary knock-on atom) production
//!
//! When \ref settings::recoil_production is enabled, each continuous-energy
//! neutron collision creates secondary particles describing the residual
//! nucleus and, optionally, the light ions that the reaction emits. These
//! particles are scored by ParticleProductionFilter and are not transported.
//!
//! The residual momentum follows from momentum conservation once every other
//! emitted particle is known (Eqs. 1 and 2),
//!
//! \f[ \mathbf{p}_R = \mathbf{p}_\text{in} - \sum_i \mathbf{p}_i, \qquad
//!     E_R = \frac{|\mathbf{p}_R|^2}{2 M_R}. \f]
//!
//! The transported neutron is used exactly as sampled. Additional neutrons and
//! capture photons are sampled from evaluated distributions, and light ions,
//! which have no distribution in the processed data, are constructed. All are
//! subject to the event energy budget, which keeps the internal energy
//! \f$U_i\f$ of Eq. (3) nonnegative.
//!
//! Equation, section, and table numbers in recoil.h and recoil.cpp refer to
//! P. K. Romano and E. E. Peterson, "Direct nuclear recoil and light-ion
//! production in OpenMC," arXiv:XXXX.XXXXX (2026). See also the recoil section
//! of the theory and methods documentation.
//==============================================================================

namespace recoil {

//! Charge and mass number of a nuclide or light ion
struct NuclearNumbers {
  int Z {0};
  int A {0};

  //! Whether the values identify a physically possible nucleon inventory
  constexpr bool is_valid() const { return Z >= 0 && A > 0 && Z <= A; }

  constexpr NuclearNumbers& operator+=(NuclearNumbers other)
  {
    Z += other.Z;
    A += other.A;
    return *this;
  }

  constexpr NuclearNumbers& operator-=(NuclearNumbers other)
  {
    Z -= other.Z;
    A -= other.A;
    return *this;
  }
};

constexpr NuclearNumbers operator+(NuclearNumbers lhs, NuclearNumbers rhs)
{
  return lhs += rhs;
}

constexpr NuclearNumbers operator-(NuclearNumbers lhs, NuclearNumbers rhs)
{
  return lhs -= rhs;
}

//==============================================================================
//! \name Shared kinematic relations
//!
//! Every energy budget, endpoint, and internal energy in the recoil models
//! comes from these expressions, so that all reaction types use the same
//! definition of the energy available to a channel (Sec. 2.1).
//!
//! Masses are **nuclear**, obtained from the atomic mass as
//! \f$M_\text{nuc}(Z,A) = M_\text{atom}(Z,A) - Z m_e\f$ with the five light
//! ions taken from their CODATA values. All masses in a Q-value calculation
//! must use this convention.
//! Evaluated elastic and one-neutron inelastic laws retain the target AWR with
//! which their outgoing-neutron kinematics were processed.
//! @{
//==============================================================================

//! Nuclear rest mass of a nuclide or light ion in [eV/c^2]
//!
//! \return zero when the mass is not tabulated. Mass-derived Q values require
//!         tabulated masses and must fail when one is unavailable.
double nuclear_mass_ev(NuclearNumbers za);

//! Nuclear mass less \f$A\f$ mass units, in [eV]
//!
//! Q values are built from these rather than from the masses themselves. A
//! W-184 channel differences four numbers of order 1.7e11 eV to reach one of
//! order 1e6, and a double carries about sixteen digits, so the direct
//! subtraction returns a Q good to only ten. The mass numbers cancel
//! identically, so working in excesses of order 1e7 eV recovers five digits.
double mass_excess_ev(NuclearNumbers za);

//! Mass-derived Q value of an exit channel in [eV]
//!
//! \f[ Q = \left[M_T + m_n - M_R - \sum_j m_j\right] c^2 , \f]
//!
//! where the residual \f$R\f$ is what remains after the emitted particles
//! \f$j\f$ leave. This is the ground-state rest-mass energy release, which
//! OpenMC uses when the evaluated mass-difference Q value \f$Q_M\f$ is absent
//! (Sec. 2.1.1). It differs from the ENDF reaction Q value \f$Q_I\f$ of a
//! continuum or summed reaction, which sets the reaction threshold and can lie
//! below the mass-derived value.
//!
//! \param[in] target   Charge and mass number of the target
//! \param[in] emitted  Charge and mass number of each emitted particle
//! \return Mass-derived Q value, or no value if a required mass is missing or
//!         the channel leaves an impossible residual
std::optional<double> mass_difference_q(
  NuclearNumbers target, span<const NuclearNumbers> emitted);

//! Initial internal energy \f$U_0\f$ in [eV] (Eq. 4)
//!
//! \f[ U_0 = E_\text{in} + Q - \frac{|\mathbf p_\text{in}|^2}{2M_0} \f]
//!
//! \f$M_0\f$ is the sum of the ground-state nuclear masses of all final
//! products; the rest-mass difference between the initial and final particles
//! enters through \f$Q\f$.
//!
//! \param[in] E_in     Incident neutron energy in [eV]
//! \param[in] m_final  Mass \f$M_0\f$ in [eV/c^2]
//! \param[in] q        Q value in [eV]
double final_state_internal_energy(double E_in, double m_final, double q);

//! Largest center-of-mass energy of an ion emitted from internal energy \p u
//!
//! \f[ E_{\max}^\text{cm} = U_i\,\frac{M_{i+1}}{m_{i+1} + M_{i+1}} \f]
//!
//! from Eq. (6), where the emitting state \f$i\f$ splits into the ion
//! \f$i+1\f$ and the remaining state \f$i+1\f$.
//!
//! \param[in] u    Internal energy \f$U_i\f$ of the emitting state in [eV]
//! \param[in] m_b  Mass \f$m_{i+1}\f$ of the emitted ion in [eV/c^2]
//! \param[in] m_d  Mass \f$M_{i+1}\f$ of the remaining state in [eV/c^2]
double two_body_endpoint(double u, double m_b, double m_d);

//! Internal energy \f$U_{i+1}\f$ left after a two-body emission in [eV]
//!
//! \f[ U_{i+1} = U_i - E_{i+1}^\text{cm}
//!               \left(1 + \frac{m_{i+1}}{M_{i+1}}\right) \f]
//!
//! from Eq. (7). The result is negative only if \p e_cm exceeds
//! two_body_endpoint(), apart from roundoff.
//!
//! \param[in] u     Internal energy \f$U_i\f$ of the emitting state in [eV]
//! \param[in] e_cm  Center-of-mass energy of the emitted ion in [eV]
//! \param[in] m_b   Mass \f$m_{i+1}\f$ of the emitted ion in [eV/c^2]
//! \param[in] m_d   Mass \f$M_{i+1}\f$ of the remaining state in [eV/c^2]
double internal_energy_after_emission(
  double u, double e_cm, double m_b, double m_d);

//! Internal energy \f$U_i\f$ of the system that remains in [eV] (Eq. 3)
//!
//! \f[ U_i = E_\text{in} + Q - \sum_{j=1}^{i} E_j
//!           - \frac{|\mathbf P_i|^2}{2M_i} \f]
//!
//! The last term is the kinetic energy of the remaining system's
//! center-of-mass motion, which it must retain. A negative result therefore
//! identifies an impossible partial or completed event.
//!
//! \param[in] budget          Laboratory energy budget \f$E_\text{in} + Q\f$
//!                            in [eV]
//! \param[in] energy_emitted  Laboratory kinetic energy \f$\sum_j E_j\f$ of the
//!                            emitted products in [eV]
//! \param[in] momentum        Momentum \f$\mathbf P_i\f$ of the remaining
//!                            system in [eV/c]
//! \param[in] mass            Mass \f$M_i\f$ of the remaining system in
//!                            [eV/c^2]
double remaining_internal_energy(
  double budget, double energy_emitted, Direction momentum, double mass);

//! Shape endpoint \f$E_{\max}^\text{shape}\f$ of a light-ion spectrum in [eV]
//!
//! The largest center-of-mass energy \p ion could have if it were the only
//! particle emitted from \p target and the daughter were left in its ground
//! state: Eq. (6) for that single-ion channel, with a Q value from ground-state
//! masses plus the target excitation (Sec. 2.3.1). It depends only on the
//! incident energy, the target, and the ion species.
//!
//! \param[in] E_in               Incident neutron energy in [eV]
//! \param[in] target             Charge and mass number of the target
//! \param[in] ion                Charge and mass number of the emitted ion
//! \param[in] target_excitation  Target excitation \f$E_T^*\f$ in [eV]
//! \return Shape endpoint, or zero if a required mass is missing
double shape_endpoint(double E_in, NuclearNumbers target, NuclearNumbers ion,
  double target_excitation = 0.0);

//! @}

//! Recoil products following an elastic scattering event
//!
//! The recoiling target receives the momentum transfer
//! \f$\mathbf q = \mathbf p_\text{in} - \mathbf p_\text{out}\f$ and the energy
//! \f$|\mathbf q|^2/2M_T\f$ of Eq. (10), which is the final energy of a target
//! initially at rest. When target motion was sampled, this differs from the
//! moving target's final laboratory energy (Sec. 2.2.1).
//!
//! \param[in,out] p        Colliding neutron, after the outgoing state is set
//! \param[in] nuc          Target nuclide
//! \param[in] E_in         Incident neutron energy in [eV]
//! \param[in] u_in         Incident neutron direction
//! \param[in] E_out        Outgoing neutron energy in [eV]
//! \param[in] u_out        Outgoing neutron direction
void from_elastic(Particle& p, const Nuclide& nuc, double E_in, Direction u_in,
  double E_out, Direction u_out);

//! Recoil products following a reaction that emits neutrons
//!
//! The sampled outgoing neutron is used exactly as transported. Additional
//! neutrons required by the reaction multiplicity are sampled independently
//! from the same evaluated distribution (Sec. 2.2.4), light ions are
//! constructed, and a residual that breaks up is treated as a two-body decay
//! (Sec. 2.2.2), all within the event's energy budget.
//!
//! \param[in,out] p    Colliding neutron, after the outgoing state is set
//! \param[in] nuc      Target nuclide
//! \param[in] rx       Reaction that was sampled
//! \param[in] wgt      Collision weight before any neutron-yield scaling
//! \param[in] E_in     Incident neutron energy in [eV]
//! \param[in] u_in     Incident neutron direction
//! \param[in] E_out    Sampled outgoing neutron energy in [eV]
//! \param[in] u_out    Sampled outgoing neutron direction
//! \param[in] yield    Neutron yield of the reaction at \p E_in
void from_inelastic(Particle& p, const Nuclide& nuc, const Reaction& rx,
  double wgt, double E_in, Direction u_in, double E_out, Direction u_out,
  double yield);

//! Recoil products following a disappearance (absorption) reaction
//!
//! Radiative capture uses sampled photons scaled to close the energy balance
//! (Sec. 2.2.5); other absorption reactions construct their light ions.
//!
//! \param[in,out] p    Colliding neutron
//! \param[in] nuc      Target nuclide
//! \param[in] rx       Reaction that was sampled
//! \param[in] weight   Weight to assign to the recoil products
//! \param[in] E_in     Incident neutron energy in [eV]
//! \param[in] u_in     Incident neutron direction
void from_absorption(Particle& p, const Nuclide& nuc, const Reaction& rx,
  double weight, double E_in, Direction u_in);

//! Initialize the data needed to produce recoil products for one reaction
//!
//! This validates the exit channel and selects its Q value (Sec. 2.1.1) while
//! nuclear data are loaded so those operations are not repeated during
//! transport.
void initialize_reaction(const Nuclide& nuc, Reaction& rx);

//! Nuclear rest mass of a particle in [eV/c^2]
//!
//! Returns zero for photons and the free-particle mass for electrons. Nuclear
//! identities use \ref nuclear_mass_ev and fall back to \f$A\f$ atomic mass
//! units only when a tabulated mass is absent.
//! This fallback is suitable for an inertial denominator when the evaluated Q
//! is already known; mass-derived Q values must use \ref nuclear_mass_ev
//! directly and fail if it returns zero.
double particle_mass_ev(ParticleType type);

//! Fitted coefficients of the light-ion energy distribution (Table 1)
struct LightIonParams {
  double r0 {1.4316396961335198}; //!< radius coefficient [fm], Eq. (15)
  double g {0.45709435780153407}; //!< Coulomb exponent scale, Eq. (16)
  double nu {1.12661746211371};   //!< remaining-energy exponent, Eq. (13)
};

//! Sample the center-of-mass energy of an emitted light ion
//!
//! Evaluates light_ion_log_pdf() on a fixed 64-interval grid over
//! \f$[0, E_{\max}^\text{event}]\f$, forms the cumulative distribution, and
//! inverts it (Sec. 2.3.1).
//!
//! \param[in] E_max_shape  Shape endpoint \f$E_{\max}^\text{shape}\f$ in [eV];
//!                         see shape_endpoint()
//! \param[in] E_max_event  Largest energy \f$E_{\max}^\text{event}\f$ available
//!                         to the ion in this event in [eV]; the spectrum is
//!                         truncated at this energy and renormalized
//! \param[in] emitted      Charge and mass number of the emitted ion
//! \param[in] daughter     Charge and mass number of the daughter nucleus
//! \param[in] seed         Pseudorandom number seed pointer
//! \param[in] par          Light-ion spectrum parameters
double sample_light_ion_energy(double E_max_shape, double E_max_event,
  NuclearNumbers emitted, NuclearNumbers daughter, uint64_t* seed,
  const LightIonParams& par = {});

//! Kalbach-Mann slope parameter \f$a_\text{K88}\f$ from the 1988 systematics
//!
//! Computed from the entrance- and exit-channel energies and liquid-drop
//! separation energies of C. Kalbach, Phys. Rev. C 37, 2350 (1988). OpenMC
//! multiplies it by the fitted coefficient \f$s_a\f$ (Sec. 2.3.1).
//!
//! \param[in] E_in     Incident neutron energy in [eV]
//! \param[in] E_cm     Emitted particle center-of-mass energy in [eV]
//! \param[in] emitted  Charge and mass number of the emitted particle
//! \param[in] target   Charge and mass number of the target
double kalbach_slope(
  double E_in, double E_cm, NuclearNumbers emitted, NuclearNumbers target);

//! Sample \f$f(\mu) \propto \cosh(a\mu) + r\sinh(a\mu)\f$ (Eq. 17) exactly
//!
//! \param[in] slope  Kalbach slope \f$a\f$
//! \param[in] r      Pre-equilibrium fraction, in [0, 1]
//! \param[in] seed   Pseudorandom number seed pointer
double sample_kalbach_mu(double slope, double r, uint64_t* seed);

//! Natural logarithm of the unnormalized light-ion energy distribution
//!
//! The surrogate of Eq. (13),
//!
//! \f[ f(E) \propto E\,T_C(E)
//!     \left(1 - \frac{E}{E_{\max}^\text{shape}}\right)^{\nu} , \f]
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
//! to evaluated charged-particle spectra (Sec. 2.3.2).
//!
//! The logarithm is returned because the spectrum far below the barrier spans
//! hundreds of decades and would underflow. \f$\ln T_C\f$ is evaluated without
//! overflow and without an artificial bound on the exponent.
//!
//! \param[in] E            Center-of-mass ion energy in [eV]
//! \param[in] E_max_shape  Shape endpoint \f$E_{\max}^\text{shape}\f$ in [eV]
//! \param[in] emitted      Charge and mass number of the emitted ion
//! \param[in] daughter     Charge and mass number of the daughter nucleus
//! \param[in] par          Light-ion spectrum parameters
//! \return \f$\ln f(E)\f$ up to an additive constant, or \f$-\infty\f$ outside
//!         \f$(0, E_{\max}^\text{shape})\f$
double light_ion_log_pdf(double E, double E_max_shape, NuclearNumbers emitted,
  NuclearNumbers daughter, const LightIonParams& par = {});

//! Fitted coefficients of the light-ion angular distribution (Table 1)
//!
//! \f$c_0\f$ to \f$c_4\f$ define the pre-equilibrium fraction \f$r\f$ of
//! Eq. (18), and slope_scale is \f$s_a\f$, which multiplies the Kalbach slope
//! in Eq. (17). Named levels and other two-body channels are sampled
//! isotropically instead (Sec. 2.2.3).
struct AngularParams {
  double c0 {-8.42909};         //!< constant
  double c1 {4.89255};          //!< coefficient of x = E/E_max_shape
  double c2 {9.85086};          //!< coefficient of log(1 + E_in / 10 MeV)
  double c3 {-7.85305};         //!< coefficient of A_D^(-1/3)
  double c4 {5.69894};          //!< coefficient of the daughter neutron excess
  double slope_scale {0.99102}; //!< s_a, multiplies the Kalbach 1988 slope
};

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
//! \param[in] par           Calibration parameters
double kalbach_precompound_fraction(double E_cm, double E_max_shape,
  double E_in, NuclearNumbers daughter, const AngularParams& par = {});

} // namespace recoil
} // namespace openmc

#endif // OPENMC_RECOIL_H
