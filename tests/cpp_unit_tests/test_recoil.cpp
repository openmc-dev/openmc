#include <algorithm>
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
    CHECK(std::abs(recoil::residual_excitation(u, e_max, m_b, m_d)) < 1.0e-6);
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

TEST_CASE("Light-ion spectrum matches its closed form at reference points")
{
  // The fitted constants are only meaningful for the exact functional form
  // they were fitted with, so pin that form against an independent
  // evaluation. The Coulomb constant and fine-structure constant below are
  // CODATA 2018 values, not OpenMC's.
  constexpr double COULOMB_MEV_FM = 1.439964548;
  constexpr double ALPHA = 1.0 / 137.035999084;
  const recoil::LightIonParams par {};

  struct Case {
    const char* name;
    recoil::NuclearNumbers ion, daughter;
  };
  const Case cases[] = {
    {"p + Fe55", {1, 1}, {25, 55}},
    {"alpha + Cr53", {2, 4}, {24, 53}},
    {"He3 + W182", {2, 3}, {72, 182}},
  };
  const double E_max = 30.0e6;
  for (const auto& c : cases) {
    INFO(c.name);
    double Z_prod = c.ion.Z * c.daughter.Z;
    double radius =
      par.r0 * (std::cbrt(double(c.ion.A)) + std::cbrt(double(c.daughter.A)));
    double V_C = 1.0e6 * COULOMB_MEV_FM * Z_prod / radius;
    REQUIRE(V_C < E_max);

    // T_C = 1/2 at the barrier top
    double expected =
      std::log(V_C) + par.nu * std::log1p(-V_C / E_max) - std::log(2.0);
    CHECK(recoil::light_ion_log_pdf(V_C, E_max, c.ion, c.daughter) ==
          Approx(expected).margin(1.0e-6));

    // At V_C/4 the Sommerfeld parameter is twice its barrier value
    double m_b = recoil::nuclear_mass_ev(c.ion);
    double m_d = recoil::nuclear_mass_ev(c.daughter);
    double mu = m_b * m_d / (m_b + m_d);
    double eta_barrier = Z_prod * ALPHA * std::sqrt(mu / (2.0 * V_C));
    double arg = 2.0 * PI * par.g * eta_barrier;
    double E = 0.25 * V_C;
    expected = std::log(E) + par.nu * std::log1p(-E / E_max) -
               (arg + std::log1p(std::exp(-arg)));
    CHECK(recoil::light_ion_log_pdf(E, E_max, c.ion, c.daughter) ==
          Approx(expected).margin(1.0e-6));
  }
}

TEST_CASE("Kalbach slope matches the published systematics")
{
  // Independent evaluation of Kalbach's liquid-drop expression for 14 MeV
  // neutron-induced alpha emission from Fe-56 at E_cm = 8 MeV.
  CHECK(recoil::kalbach_slope(14.0e6, 8.0e6, {2, 4}, {26, 56}) ==
        Approx(0.720158564746175).epsilon(1.0e-12));
}

TEST_CASE("Kalbach cosine sampler stays symmetric at large slope")
{
  // For r = 0, cosh(a mu) is symmetric with E[|mu|] = 1 - (cosh a - 1)/(a sinh
  // a). At a = 25, naive log(t + sqrt(t^2 + 1)) cancels to 0 for negative t and
  // collapses the backward hemisphere to -1.
  constexpr double slope = 25.0;
  uint64_t seed = 1234567ULL;
  constexpr int N = 100000;
  double sum_pos = 0.0;
  double sum_neg = 0.0;
  int n_pos = 0;
  int n_neg = 0;
  for (int i = 0; i < N; ++i) {
    double mu = recoil::sample_kalbach_mu(slope, 0.0, &seed);
    REQUIRE(mu >= -1.0);
    REQUIRE(mu <= 1.0);
    if (mu >= 0.0) {
      sum_pos += mu;
      ++n_pos;
    } else {
      sum_neg += mu;
      ++n_neg;
    }
  }
  double expected_abs =
    1.0 - (std::cosh(slope) - 1.0) / (slope * std::sinh(slope));
  REQUIRE(n_pos > 0);
  REQUIRE(n_neg > 0);
  CHECK(sum_pos / n_pos == Approx(expected_abs).margin(2.0e-3));
  CHECK(-sum_neg / n_neg == Approx(expected_abs).margin(2.0e-3));
}

TEST_CASE("Light-ion sampler reproduces its spectrum")
{
  // The sampler inverts a tabulated cumulative distribution, so compare the
  // full empirical CDF, not only a mean, against quadrature of the density.
  struct Case {
    const char* name;
    recoil::NuclearNumbers ion, daughter;
    double E_max, E_limit;
  };
  const Case cases[] = {
    {"p on Fe-56", {1, 1}, {26, 56}, 11.0e6, 11.0e6},
    {"alpha on W-184", {2, 4}, {74, 184}, 15.0e6, 15.0e6},
    {"alpha on W-184, truncated", {2, 4}, {74, 184}, 15.0e6, 4.0e6},
    {"neutral, no barrier", {0, 1}, {26, 56}, 10.0e6, 10.0e6},
  };

  for (const auto& c : cases) {
    INFO(c.name);

    // Reference CDF by trapezoidal quadrature of the log density
    const int NQ = 20000;
    std::vector<double> f(NQ + 1);
    for (int i = 0; i <= NQ; ++i) {
      f[i] = recoil::light_ion_log_pdf(
        c.E_limit * i / NQ, c.E_max, c.ion, c.daughter);
    }
    double log_peak = *std::max_element(f.begin(), f.end());
    std::vector<double> ref(NQ + 1, 0.0);
    for (int i = 1; i <= NQ; ++i) {
      ref[i] = ref[i - 1] + 0.5 * (std::exp(f[i - 1] - log_peak) +
                                    std::exp(f[i] - log_peak));
    }
    for (auto& v : ref)
      v /= ref[NQ];

    // Empirical CDF of the sampler on the same grid
    uint64_t seed = 20240814ULL;
    const int N = 200000;
    std::vector<int> hist(NQ, 0);
    for (int i = 0; i < N; ++i) {
      double E = recoil::sample_light_ion_energy(
        c.E_max, c.E_limit, c.ion, c.daughter, &seed);
      REQUIRE(E >= 0.0);
      REQUIRE(E <= c.E_limit);
      ++hist[std::min(static_cast<int>(E / c.E_limit * NQ), NQ - 1)];
    }

    // Kolmogorov-Smirnov distance. The 99.9% critical value for N = 2e5 is
    // 0.0044; the margin allows for the sampler's tabulated approximation.
    double cum = 0.0, ks = 0.0;
    for (int i = 0; i < NQ; ++i) {
      cum += hist[i] / static_cast<double>(N);
      ks = std::max(ks, std::abs(cum - ref[i + 1]));
    }
    CHECK(ks < 0.01);
  }

  // A channel with no available energy or nonpositive event limit returns zero
  uint64_t seed = 7ULL;
  CHECK(
    recoil::sample_light_ion_energy(0.0, 0.0, {2, 4}, {24, 52}, &seed) == 0.0);
  CHECK(recoil::sample_light_ion_energy(10.0e6, 0.0, {2, 4}, {24, 52}, &seed) ==
        0.0);
  CHECK(recoil::sample_light_ion_energy(
          10.0e6, -1.0, {2, 4}, {24, 52}, &seed) == 0.0);
}
