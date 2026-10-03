#ifndef OPENMC_TALLIES_FILTER_DELAYEDGROUPBORN_H
#define OPENMC_TALLIES_FILTER_DELAYEDGROUPBORN_H

#include <string>

#include "openmc/array.h"
#include "openmc/span.h"
#include "openmc/tallies/filter.h"
#include "openmc/vector.h"

namespace openmc {

//==============================================================================
//! Bins events by the delayed group that the particle was born from.
//!
//! The bin of an event is given by Particle::delayed_group(), which is set from
//! the source site that the particle was started from and does not change
//! along its history: g = 1, ..., MAX_DELAYED_GROUPS for a delayed neutron
//! emitted by a precursor of group g, and 0 for a prompt fission neutron, also
//! when a fixed-source calculation transports fission neutrons as secondary
//! particles. Neutrons produced by (n,xn) reactions or by splitting keep the
//! group of the neutron that they come from. Secondary particles other than
//! neutrons, such as photons, and external source particles are started from
//! sites that carry group 0 unless a source file gives another, so they count
//! as prompt-born. The value is constant along a history, so the filter works
//! with any estimator. Unlike DelayedGroupFilter, which bins the fission
//! neutrons produced in an event, this filter bins the event itself and needs
//! no special scoring.
//==============================================================================

class DelayedGroupBornFilter : public Filter {
public:
  //----------------------------------------------------------------------------
  // Constructors, destructors

  DelayedGroupBornFilter() { map_.fill(C_NONE); }
  ~DelayedGroupBornFilter() = default;

  //----------------------------------------------------------------------------
  // Methods

  std::string type_str() const override { return "delayedgroupborn"; }
  FilterType type() const override { return FilterType::DELAYED_GROUP_BORN; }

  void from_xml(pugi::xml_node node) override;

  void get_all_bins(const Particle& p, TallyEstimator estimator,
    FilterMatch& match) const override;

  void to_statepoint(hid_t filter_group) const override;

  std::string text_label(int bin) const override;

  //----------------------------------------------------------------------------
  // Accessors

  const vector<int>& groups() const { return groups_; }

  //! Set the birth delayed groups, one per bin
  //
  //! \param[in] groups  Distinct groups in [0, MAX_DELAYED_GROUPS], where 0
  //!    means prompt-born. An invalid list leaves the filter unchanged.
  void set_groups(span<const int> groups);

private:
  //----------------------------------------------------------------------------
  // Data members

  //! Birth delayed group of each bin (0 = prompt-born)
  vector<int> groups_;

  //! Filter bin index of each birth delayed group (C_NONE = no bin)
  array<int, MAX_DELAYED_GROUPS + 1> map_;
};

} // namespace openmc
#endif // OPENMC_TALLIES_FILTER_DELAYEDGROUPBORN_H
