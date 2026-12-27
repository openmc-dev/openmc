#ifndef OPENMC_TALLIES_FILTER_ENERGY_BORN_H
#define OPENMC_TALLIES_FILTER_ENERGY_BORN_H

#include "openmc/tallies/filter_energy.h"
#include <string>

namespace openmc {

//==============================================================================
//! Bins tally events based on the birth energy of the particle.
//==============================================================================

class EnergyBornFilter : public EnergyFilter {
public:
  // Inherit constructors from EnergyFilter (handles default and array
  // initialization)
  using EnergyFilter::EnergyFilter;

  // Destructor
  ~EnergyBornFilter() = default;

  // Methods
  std::string type_str() const override { return "energyborn"; }
  FilterType type() const override { return FilterType::ENERGYBORN; }

  void get_all_bins(const Particle& p, TallyEstimator estimator,
    FilterMatch& match) const override;

  std::string text_label(int bin) const override;
};

} // namespace openmc

#endif // OPENMC_TALLIES_FILTER_ENERGY_BORN_H