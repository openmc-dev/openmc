#include <cmath>
#include <vector>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "openmc/constants.h"
#include "openmc/endf.h"
#include "openmc/recoil.h"

using namespace openmc;
using Catch::Approx;

TEST_CASE("Exit channels of exclusive reactions")
{
  auto check = [](int mt, ExitChannel expected) {
    INFO("MT=" << mt);
    auto channel = reaction_exit_channel(mt);
    REQUIRE(channel.has_value());
    CHECK(channel->neutron == expected.neutron);
    CHECK(channel->proton == expected.proton);
    CHECK(channel->deuteron == expected.deuteron);
    CHECK(channel->triton == expected.triton);
    CHECK(channel->he3 == expected.he3);
    CHECK(channel->alpha == expected.alpha);
  };
  check(ELASTIC, {1});
  check(N_N1, {1});
  check(N_2N, {2});
  check(N_NA, {1, 0, 0, 0, 0, 1});
  check(N_NPA, {1, 1, 0, 0, 0, 1});
  check(N_GAMMA, {});
  check(N_P0, {0, 1});
  check(N_AC, {0, 0, 0, 0, 0, 1});

  // Reactions whose products cannot be inferred
  for (int mt : {MISC, N_FISSION, N_DISAPPEAR, N_XA}) {
    CHECK_FALSE(reaction_exit_channel(mt).has_value());
  }

  // Discrete-level identification includes (n,n'), (n,2n), and charged levels
  CHECK(is_discrete_level(N_N1));
  CHECK_FALSE(is_discrete_level(N_NC));
  CHECK(is_discrete_level(N_2N0));
  CHECK(is_discrete_level(N_2NC - 1));
  CHECK_FALSE(is_discrete_level(N_2NC));
  CHECK(is_discrete_level(N_P0));
  CHECK_FALSE(is_discrete_level(N_PC));
}

TEST_CASE("Mass-difference Q values match AME2020")
{
  // Reference values are computed from AME2020 atomic masses [Wang et al.,
  // Chin. Phys. C 45, 030003 (2021)]. They differ from the nuclear-mass
  // convention used by OpenMC only by atomic electron binding, which is below
  // 100 eV for these reactions.
  const recoil::NuclearNumbers n {0, 1}, p {1, 1}, t {1, 3}, a {2, 4};
  struct Case {
    const char* name;
    recoil::NuclearNumbers target;
    std::vector<recoil::NuclearNumbers> emitted; //!< light particles only
    double q;
  };
  const Case cases[] = {
    {"Fe56(n,n')", {26, 56}, {n}, 0.0},
    {"Li6(n,t)He4", {3, 6}, {t}, 4783471.8},
    {"B10(n,a)Li7", {5, 10}, {a}, 2789908.3},
    {"Fe56(n,p)Mn56", {26, 56}, {p}, -2913150.0},
    {"Fe56(n,2n)Fe55", {26, 56}, {n, n}, -11197059.3},
    {"W184(n,a)Hf181", {74, 184}, {a}, 7343906.8},
  };
  for (const auto& c : cases) {
    INFO(c.name);
    auto q = recoil::mass_difference_q(c.target,
      span<const recoil::NuclearNumbers> {c.emitted.data(), c.emitted.size()});
    REQUIRE(q);
    CHECK(*q == Approx(c.q).margin(1.0e3));
  }

  // A missing mass or an impossible residual is reported, not invented
  CHECK_FALSE(recoil::mass_difference_q(
    {60, 300}, span<const recoil::NuclearNumbers> {&p, 1}));
  recoil::NuclearNumbers three_alphas[] {a, a, a};
  CHECK_FALSE(recoil::mass_difference_q(
    {2, 4}, span<const recoil::NuclearNumbers> {three_alphas, 3}));
}

TEST_CASE("Two-body endpoints reproduce thermal reaction product energies")
{
  // At 0.0253 eV the incident momentum is negligible, so the light product
  // carries Q M_D / (m_b + M_D).
  constexpr double E_thermal = 0.0253;
  struct Case {
    const char* name;
    recoil::NuclearNumbers target, ion, daughter;
    double e_ion; // [eV]
  };
  const Case cases[] = {
    {"Li6(n,t)He4: triton", {3, 6}, {1, 3}, {2, 4}, 2.7279e6},
    {"Li6(n,t)He4: alpha", {3, 6}, {2, 4}, {1, 3}, 2.0556e6},
    {"B10(n,a0)Li7: alpha", {5, 10}, {2, 4}, {3, 7}, 1.7765e6},
  };
  for (const auto& c : cases) {
    INFO(c.name);
    auto q = recoil::mass_difference_q(
      c.target, span<const recoil::NuclearNumbers> {&c.ion, 1});
    REQUIRE(q);
    double m_b = recoil::nuclear_mass_ev(c.ion);
    double m_d = recoil::nuclear_mass_ev(c.daughter);
    double u = recoil::final_state_internal_energy(E_thermal, m_b + m_d, *q);
    double e_max = recoil::two_body_endpoint(u, m_b, m_d);
    CHECK(e_max == Approx(c.e_ion).margin(1.0e3));
    CHECK(recoil::shape_endpoint(E_thermal, c.target, c.ion) ==
          Approx(e_max).epsilon(1.0e-12));
    CHECK(std::abs(recoil::internal_energy_after_emission(u, e_max, m_b, m_d)) <
          1.0e-6);
  }

  // Target excitation raises the endpoint by the ion's share of it
  recoil::NuclearNumbers target {61, 148}, ion {1, 1};
  double m_ion = recoil::nuclear_mass_ev(ion);
  double m_daughter = recoil::nuclear_mass_ev({60, 148});
  double ground = recoil::shape_endpoint(14.e6, target, ion);
  double excited = recoil::shape_endpoint(14.e6, target, ion, 137900.0);
  CHECK(
    excited - ground == Approx(137900.0 * m_daughter / (m_ion + m_daughter)));
}

TEST_CASE("Kalbach slope matches the published systematics")
{
  // Independent evaluation of Kalbach's liquid-drop expression for 14 MeV
  // neutron-induced alpha emission from Fe-56 at E_cm = 8 MeV.
  CHECK(recoil::kalbach_slope(14.0e6, 8.0e6, {2, 4}, {26, 56}) ==
        Approx(0.720158564746175).epsilon(1.0e-12));
}
