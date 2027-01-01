#include "openmc/xsdata.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "openmc/constants.h"
#include "openmc/scattdata.h"

using Catch::Matchers::WithinRel;
using openmc::XsData;

namespace {

// One energy group and one delayed group
XsData make_xsdata(double delayed_nu_fission, double decay_rate)
{
  XsData xs(true, openmc::AngleDistributionType::LEGENDRE, 1, 1, 1, 1);
  xs.total.fill(1.0);
  xs.absorption.fill(1.0);
  xs.prompt_nu_fission.fill(1.0);
  xs.chi_prompt.fill(1.0);
  xs.chi_delayed.fill(1.0);
  xs.delayed_nu_fission.fill(delayed_nu_fission);
  xs.decay_rate.fill(decay_rate);

  openmc::tensor::Tensor<int> gmin({1}, 0);
  openmc::tensor::Tensor<int> gmax({1}, 0);
  xs.scatter[0]->init(gmin, gmax, {{1.0}}, {{{1.0}}});
  return xs;
}

double combined_decay_rate(const openmc::vector<XsData*>& those_xs,
  const openmc::vector<double>& scalars)
{
  XsData xs(true, openmc::AngleDistributionType::LEGENDRE, 1, 1, 1, 1);
  xs.combine(those_xs, scalars);
  return xs.decay_rate(0, 0);
}

} // namespace

TEST_CASE("Combining XsData averages decay rates over delayed neutrons")
{
  XsData a = make_xsdata(0.1, 2.0);
  XsData b = make_xsdata(0.3, 10.0);

  // The density does not change how fast precursors decay
  REQUIRE_THAT(combined_decay_rate({&a}, {5.0}), WithinRel(2.0, 1e-12));

  // (2*0.1*2 + 1*0.3*10) / (2*0.1 + 1*0.3)
  REQUIRE_THAT(
    combined_decay_rate({&a, &b}, {2.0, 1.0}), WithinRel(6.8, 1e-12));

  // Constituents that do not produce delayed neutrons have no effect
  XsData c = make_xsdata(0.0, 7.0);
  REQUIRE_THAT(
    combined_decay_rate({&a, &c}, {2.0, 1.0}), WithinRel(2.0, 1e-12));
  REQUIRE_THAT(combined_decay_rate({&c}, {1.0}), WithinRel(0.0, 1e-12));
}
