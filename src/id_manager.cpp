#include "openmc/id_manager.h"

#include <algorithm> // for max
#include <stdexcept>

#include <fmt/core.h>

#include "openmc/error.h"
#include "openmc/hdf5_interface.h"

namespace openmc {

//==============================================================================
// IDManagerMixin implementation
//==============================================================================

hid_t IDManagerMixin::create_id_group(
  hid_t parent, const std::string& name) const
{
  return create_group(parent, fmt::format("{} {}", name, id_));
}

hid_t IDManagerMixin::open_id_group(hid_t parent, const std::string& name) const
{
  return open_group(parent, fmt::format("{} {}", name, id_));
}

void IDManagerMixin::read_id(pugi::xml_node node)
{
  if (check_for_node(node, "id")) {
    this->set_id(std::stoi(get_node_value(node, "id")));
  } else {
    fatal_error(fmt::format("Must specify id for <{}> element.", node.name()));
  }
}

void IDManagerMixin::assign_unique_id(
  std::unordered_map<int32_t, int32_t>& map, int32_t id, const char* name)
{
  if (index_ == C_NONE) {
    throw std::runtime_error {fmt::format(
      "Cannot assign an ID to one of the {} before its index is set.", name)};
  }

  if (id < 0 && id != C_NONE) {
    throw std::runtime_error {
      fmt::format("Invalid ID for one of the {}: {}", name, id)};
  }

  // Make sure no other object has the requested ID
  if (id != C_NONE && id != id_ && map.find(id) != map.end()) {
    throw std::runtime_error {
      fmt::format("Two {} have the same ID: {}", name, id)};
  }

  // If no ID is specified, auto-assign the next ID in the sequence
  if (id == C_NONE) {
    id = 0;
    for (const auto& kv : map) {
      id = std::max(id, kv.first);
    }
    ++id;
  }

  // Clear the existing map entry if it belongs to this object
  if (id_ != C_NONE) {
    auto it = map.find(id_);
    if (it != map.end() && it->second == index_) {
      map.erase(it);
    }
  }

  // Update ID and entry in the map
  id_ = id;
  map[id] = index_;
}

} // namespace openmc
