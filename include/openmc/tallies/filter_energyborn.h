#ifndef OPENMC_TALLIES_FILTER_ENERGY_BORN_H
#define OPENMC_TALLIES_FILTER_ENERGY_BORN_H

#include "openmc/tallies/filter_energy.h"
#include <string>

namespace openmc {

//==============================================================================
// Filter tally events according to the energy at the start of the particle
// history. Secondary particles inherit their parent's E_born, so their
// individual emission energies do not determine the filter bin. New histories
// started from source or fission-bank sites use the site's energy when no
// positive E_born value is already stored.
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