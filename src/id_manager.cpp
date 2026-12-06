#include "openmc/id_manager.h"

#include <algorithm> // for max
#include <stdexcept>

#include <fmt/core.h>

#include "openmc/error.h"

namespace openmc {
namespace detail {

void assign_unique_id(IDMap& map, int32_t& current_id, int32_t index,
  int32_t id, std::string_view name)
{
  if (id < 0 && id != C_NONE) {
    throw std::runtime_error {fmt::format("Invalid {} ID: {}", name, id)};
  }

  // Make sure no other object has the requested ID
  if (id != C_NONE && id != current_id && map.find(id) != map.end()) {
    throw std::runtime_error {
      fmt::format("Another {} already uses ID {}", name, id)};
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
  if (current_id != C_NONE) {
    auto it = map.find(current_id);
    if (it != map.end() && it->second == index) {
      map.erase(it);
    }
  }

  current_id = id;
  map[id] = index;
}

void read_xml_id(pugi::xml_node node, IDMap& map, int32_t& current_id,
  int32_t index, std::string_view name)
{
  if (!check_for_node(node, "id")) {
    fatal_error(fmt::format("Must specify id for <{}> element.", node.name()));
  }
  try {
    assign_unique_id(
      map, current_id, index, std::stoi(get_node_value(node, "id")), name);
  } catch (const std::runtime_error& e) {
    fatal_error(e.what());
  }
}

void unregister_id(IDMap& map, int32_t id, int32_t index)
{
  if (id == C_NONE)
    return;
  auto it = map.find(id);
  if (it != map.end() && it->second == index) {
    map.erase(it);
  }
}

hid_t create_id_group(hid_t parent, std::string_view name, int32_t id)
{
  return create_group(parent, fmt::format("{} {}", name, id));
}

hid_t open_id_group(hid_t parent, std::string_view name, int32_t id)
{
  return open_group(parent, fmt::format("{} {}", name, id));
}

} // namespace detail
} // namespace openmc
