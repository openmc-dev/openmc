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
//! neutron collision creates secondary particles describing the recoil nucleus
//! and, optionally, the light ions that the reaction emits. These particles
//! are scored by ParticleProductionFilter and are not transported.
//!
//! Every model here is built on the same nonrelativistic momentum balance,
//!
//! \f[ \mathbf{p}_R = \mathbf{p}_{n,\text{in}} + \mathbf{p}_{T,\text{in}}
//!                  - \sum_i \mathbf{p}_i, \qquad
//!     E_R = \frac{|\mathbf{p}_R|^2}{2 M_R}, \f]
//!
//! where the sum runs over every emitted particle. Products that OpenMC
//! samples from evaluated data (the outgoing neutron, capture photons) are used
//! exactly as sampled; products for which the library carries no distribution
//! (light charged particles, additional neutrons of a multiplicity > 1 channel)
//! are modeled subject to the event's remaining energy budget so that
//! \f$\sum_i E_i + E_R \le E_\text{in} + Q\f$ holds by construction.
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
//! \name Kinematic contract
//!
//! Every energy budget, endpoint and excitation in this file comes from these
//! shared expressions, so that all reaction families agree about what "the
//! energy available to this channel" means.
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

//! Ground-state mass budget of an exit channel in [eV]
//!
//! \f[ Q_M = \left[M_T + m_n - M_D - \sum_j m_j\right] c^2 \f]
//!
//! where the daughter \f$D\f$ is whatever the emitted particles leave behind.
//! This is the rest-mass energy release, which is what an event budget needs.
//! It is *not* what ENDF MF=3 \c QI holds for a continuum, level-range or
//! summation channel, where \c QI is a threshold-setting value that can lie
//! below \f$Q_M\f$.
//!
//! \param[in] target     Charge and mass number of the target
//! \param[in] emitted  Charge and mass number of each emitted particle
//! \return Ground-state mass difference, or no value if a required mass is
//!         missing or the channel leaves an impossible daughter
std::optional<double> mass_difference_q(
  NuclearNumbers target, span<const NuclearNumbers> emitted);

//! Energy available in the final system's rest frame in [eV]
//!
//! \f[ U_0 = E_\text{in} + Q
//!       - \frac{|\mathbf p_n|^2}{2M_\text{final}} \f]
//!
//! \f$M_\text{final}\f$ is the additive ground-state nuclear mass of all final
//! products. Q and excitation are energy releases; their \f$1/c^2\f$
//! contributions to inertia are neglected in this nonrelativistic model.
double final_state_internal_energy(double E_in, double m_final, double q);

//! Largest center-of-mass energy ion \p m_b can take from internal energy \p u
//!
//! \f[ E_{b,\max} = u\,\frac{M_D}{m_b + M_D} \f]
double two_body_endpoint(double u, double m_b, double m_d);

//! Internal energy left in the daughter after a two-body emission in [eV]
//!
//! \f[ E_x = u - E_b^\text{cm}\left(1 + \frac{m_b}{M_D}\right) \f]
//!
//! Negative only if \p e_cm exceeded two_body_endpoint(), which every caller
//! should assert rather than clamp.
double residual_excitation(double u, double e_cm, double m_b, double m_d);

//! Internal energy left in a system with laboratory momentum \p momentum
//!
//! \f[ U = B - K_\text{emitted} - \frac{|\mathbf{P}|^2}{2M} \f]
//!
//! The translational term is the minimum kinetic energy the remaining mass
//! must retain. A negative result therefore identifies an impossible partial
//! or completed event.
//!
//! \param[in] budget       Total laboratory kinetic-energy budget in [eV]
//! \param[in] energy_emitted  Kinetic energy assigned to products [eV]
//! \param[in] momentum     Momentum of the remaining system in [eV/c]
//! \param[in] mass         Rest mass of the remaining system in [eV/c^2]
double remaining_internal_energy(
  double budget, double energy_emitted, Direction momentum, double mass);

//! Endpoint of the channel that emits \p ion alone from \p target, in [eV]
//!
//! Sets the shape of the modeled spectrum: the \f$(1-E/E_\text{max})^\nu\f$
//! factor is the level density of the daughter that ion would leave if nothing
//! else were emitted. Built from masses and the entrance CM energy, never from
//! an evaluated Q, because the MT one would reach for is often a level range.
//!
//! \return zero if a required mass is missing
//! \param[in] target_excitation Target excitation above ground [eV]
double shape_endpoint(double E_in, NuclearNumbers target, NuclearNumbers ion,
  double target_excitation = 0.0);

//! @}

//! Recoil products following an elastic scattering event
//!
//! The recoil secondary particle contains the neutron momentum transfer and
//! its associated target-rest-frame kinetic energy. It is not the target's
//! final laboratory kinetic energy or its signed laboratory kinetic-energy
//! change.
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
//! from the same evaluated distribution, and light charged particles in the
//! exit channel are modeled, both within the event's energy budget.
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
//! This validates the exit channel and chooses its energy-release value while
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

//! Fitted constants of the light-ion spectrum
struct LightIonParams {
  double r0 {1.4316396961335198}; //!< effective barrier radius in [fm]
  double g {0.45709435780153407}; //!< scales the WKB barrier exponent
  double nu {
    1.12661746211371}; //!< endpoint exponent of the level-density factor
};

//! Center-of-mass kinetic energy of a light ion emitted from an excited system
//!
//! Samples the empirical evaporation spectrum described in
//! \ref light_ion_log_pdf() by inverting a fixed-grid cumulative distribution
//! constructed in log space.
//!
//! \param[in] E_max     Endpoint that sets the spectrum shape in [eV], namely
//!                      the kinematic maximum of the channel that emits this
//!                      ion alone
//! \param[in] E_limit   Largest energy this event can afford in [eV]; the
//!                      spectrum is sampled truncated to [0, E_limit]
//! \param[in] emitted   Charge and mass number of the emitted ion
//! \param[in] daughter  Charge and mass number of the daughter nucleus
//! \param[in] seed      Pseudorandom number seed pointer
//! \param[in] par       Light-ion spectrum parameters
double sample_light_ion_energy(double E_max, double E_limit,
  NuclearNumbers emitted, NuclearNumbers daughter, uint64_t* seed,
  const LightIonParams& par = {});

//! Kalbach-Mann slope parameter \f$a\f$ from the 1988 systematics
//!
//! Used by transport and by exact-code-path validation of the angular model.
//!
//! \param[in] E_in     Incident neutron energy in [eV]
//! \param[in] E_cm     Emitted particle center-of-mass energy in [eV]
//! \param[in] emitted  Charge and mass number of the emitted particle
//! \param[in] target   Charge and mass number of the target
double kalbach_slope(
  double E_in, double E_cm, NuclearNumbers emitted, NuclearNumbers target);

//! Sample \f$f(\mu) \propto \cosh(a\mu) + r\sinh(a\mu)\f$ by exact inversion
//!
//! \param[in] slope  Kalbach slope \f$a\f$
//! \param[in] r      Pre-equilibrium fraction, in [0, 1]
//! \param[in] seed   Pseudorandom number seed pointer
double sample_kalbach_mu(double slope, double r, uint64_t* seed);

//! Natural logarithm of the unnormalized light-ion emission spectrum
//!
//! \f[ P(E) \propto E\, T_C(E) \left(1 - E/E_\text{max}\right)^{\nu}, \qquad
//!     T_C(E) = \left[1 + e^{2\pi g (\eta(E) - \eta(V_C))}\right]^{-1}, \f]
//!
//! which is evaluated as
//!
//! \f[ \ln P(E) = \ln E - \ln\!\left(1 + e^{2\pi g[\eta(E)-\eta(V_C)]}\right)
//!     + \nu \ln\!\left(1 - E/E_\text{max}\right). \f]
//!
//! with the Sommerfeld parameter and Coulomb barrier
//!
//! \f[ \eta(E) = \frac{Z_b Z_d}{137.036}
//!                  \sqrt{\frac{m_\mathrm{red} c^2}{2E}}, \qquad
//!     V_C = \frac{\alpha\hbar c\, Z_b Z_d}
//!                {r_0 (A_b^{1/3} + A_d^{1/3})}. \f]
//!
//! The factor \f$E\,T_C(E)\f$ stands in for the inverse-reaction cross section
//! of a Weisskopf-Ewing evaporation spectrum and
//! \f$(1-E/E_\text{max})^{\nu}\f$ for the level density of the recoil, with
//! \f$\nu = n - 2\f$ for an \f$n\f$-exciton state.
//!
//! The transmission is a WKB Coulomb penetrability normalized so that
//! \f$T_C = 1/2\f$ at the barrier top. Because \f$\eta \propto E^{-1/2}\f$ the
//! decay constant itself grows as \f$E\f$ falls, which is the widening of the
//! barrier at lower energy; a transmission with a fixed diffuseness falls at
//! one rate everywhere and cannot reproduce it. The effective radius
//! \f$r_0\f$, the WKB strength \f$g\f$ and the exponent \f$\nu\f$ are
//! fitted against evaluated ENDF MF=6 charged-particle spectra rather than
//! derived from an optical model; see the recoil section of the user
//! documentation.
//!
//! \note The logarithm of the transmission is evaluated in an overflow-safe
//!       form, without an artificial bound on the exponent. This preserves
//!       relative probabilities far below the barrier even when the direct
//!       density underflows.
//!
//! The logarithmic form is used because the sub-barrier spectrum spans
//! hundreds of decades. It returns \f$-\infty\f$ outside
//! \f$(0,E_\text{max})\f$.
double light_ion_log_pdf(double E, double E_max, NuclearNumbers emitted,
  NuclearNumbers daughter, const LightIonParams& par = {});

//! Fitted constants of the light-ion angular distribution
//!
//! These constants define the logistic pre-equilibrium fraction used for
//! continuum channels. Named levels are sampled isotropically in the center of
//! mass. See the recoil methods documentation for the fitting basis and
//! expected differences from evaluated MF=6 data.
struct AngularParams {
  double c0 {-8.42909};         //!< constant
  double c1 {4.89255};          //!< coefficient of E/E_max_shape
  double c2 {9.85086};          //!< coefficient of log(1 + E_in / 10 MeV)
  double c3 {-7.85305};         //!< coefficient of A_D^(-1/3)
  double c4 {5.69894};          //!< coefficient of the daughter neutron excess
  double slope_scale {0.99102}; //!< multiplies the Kalbach 1988 slope
};

//! Pre-equilibrium fraction \f$r\f$ of the Kalbach angular distribution
//!
//! \f[ r = \left[1 + e^{-u}\right]^{-1}, \qquad
//!     u = c_0 + c_1\frac{E}{E_{\max,\text{shape}}}
//!         + c_2\ln\!\left(1 + \frac{E_\text{in}}{10\,\text{MeV}}\right)
//!         + c_3 A_D^{-1/3} + c_4\frac{N_D - Z_D}{A_D}. \f]
//!
//! \param[in] E_cm          Emitted ion center-of-mass energy in [eV]
//! \param[in] E_max_shape   Shape endpoint of the ground-state channel in [eV]
//! \param[in] E_in          Incident neutron energy in [eV]
//! \param[in] daughter      Charge and mass number of the recoil nucleus
//! \param[in] par           Calibration parameters
double kalbach_precompound_fraction(double E_cm, double E_max_shape,
  double E_in, NuclearNumbers daughter, const AngularParams& par = {});

} // namespace recoil
} // namespace openmc

#endif // OPENMC_RECOIL_H
