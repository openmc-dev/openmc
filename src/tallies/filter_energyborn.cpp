#include "openmc/tallies/filter_energyborn.h"

#include <fmt/core.h>

#include "openmc/search.h"

namespace openmc {

void EnergyBornFilter::get_all_bins(
  const Particle& p, TallyEstimator estimator, FilterMatch& match) const
{
  // Grab the birth/source energy you cache in particle_data.h
  double e_born = p.E_born();

  // Use the public bins() accessor inherited from EnergyFilter
  const auto& grid = this->bins();

  if (e_born >= grid.front() && e_born <= grid.back()) {
    auto bin = lower_bound_index(grid.begin(), grid.end(), e_born);
    match.bins_.push_back(bin);
    match.weights_.push_back(1.0);
  }
}

std::string EnergyBornFilter::text_label(int bin) const
{
  const auto& grid = this->bins();
  return fmt::format("Born Energy [{}, {})", grid[bin], grid[bin + 1]);
}

} // namespace openmc