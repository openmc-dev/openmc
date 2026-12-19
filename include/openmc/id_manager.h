//! \file id_manager.h
//! \brief Mixin providing a unique, user-facing integer ID

#ifndef OPENMC_ID_MANAGER_H
#define OPENMC_ID_MANAGER_H

#include <algorithm> // for max
#include <cstdint>
#include <stdexcept>
#include <string_view>

#include <fmt/format.h>

#include "openmc/constants.h"
#include "openmc/error.h"
#include "openmc/hdf5_interface.h"
#include "openmc/xml_interface.h"

namespace openmc {

//==============================================================================
//! Mixin that gives a model object a unique, user-facing integer ID and
//! registers it in a global ID-to-index map.
//!
//! This is the C++ counterpart of the Python IDManagerMixin. A class opts in
//! with `class Cell : public IDManagerMixin<Cell>` and provides:
//!
//!   static auto& id_registry();  // global container of the objects
//!   static auto& id_map();       // global map from ID to index
//!   static constexpr std::string_view id_name {"cell"};
//!
//! An object's index is the size of its registry when the object is
//! constructed, so objects must be appended to their registry immediately
//! after construction. An object removes its map entry when destroyed. Objects
//! can be moved but not copied, so that each ID has a single owner.
//==============================================================================

template<typename Derived>
class IDManagerMixin {
public:
  //! Get the unique ID of the object
  int32_t id() const { return id_; }

  //! Get the index of the object in its registry
  int32_t index() const { return index_; }

  //! Assign a unique ID and register the object in its ID-to-index map.
  //! Throws std::runtime_error on an invalid or duplicate ID, in which case
  //! the object and the map are left unchanged.
  //! \param[in] id  ID to assign, or C_NONE to assign the next available ID
  void set_id(int32_t id = C_NONE)
  {
    auto& map = Derived::id_map();
    if (id < 0 && id != C_NONE) {
      throw std::runtime_error {
        fmt::format("Invalid {} ID: {}", Derived::id_name, id)};
    }
    if (id != C_NONE && id != id_ && map.count(id)) {
      throw std::runtime_error {
        fmt::format("Another {} already uses ID {}", Derived::id_name, id)};
    }

    // If no ID is specified, assign the next ID after the largest in use
    if (id == C_NONE) {
      id = 0;
      for (const auto& kv : map) {
        id = std::max(id, kv.first);
      }
      ++id;
    }

    if (id > std::numeric_limits<int32_t>::max()) {
      throw std::runtime_error {
        fmt::format("ID {} exceeds maximum allowed value for {} ID type.", id,
          Derived::id_name)};
    }

    unregister_id();
    id_ = id;
    map[id] = index_;
  }

  //! Read the ID from an XML node and register the object, calling
  //! fatal_error if the ID is missing, invalid, or already in use
  void read_id(pugi::xml_node node)
  {
    if (!check_for_node(node, "id")) {
      fatal_error(
        fmt::format("Must specify id for <{}> element.", node.name()));
    }
    try {
      set_id(std::stoi(get_node_value(node, "id")));
    } catch (const std::runtime_error& e) {
      fatal_error(e.what());
    }
  }

  //! Create an HDF5 group for the object named "<id_name> <id>"
  hid_t create_id_group(hid_t parent) const
  {
    return create_group(parent, fmt::format("{} {}", Derived::id_name, id_));
  }

  //! Open an existing HDF5 group for the object named "<id_name> <id>"
  hid_t open_id_group(hid_t parent) const
  {
    return open_group(parent, fmt::format("{} {}", Derived::id_name, id_));
  }

protected:
  IDManagerMixin()
    : index_ {static_cast<int32_t>(Derived::id_registry().size())}
  {}
  IDManagerMixin(const IDManagerMixin&) = delete;
  IDManagerMixin& operator=(const IDManagerMixin&) = delete;
  IDManagerMixin(IDManagerMixin&& other) noexcept
    : id_ {other.id_}, index_ {other.index_}
  {
    other.id_ = C_NONE;
  }
  ~IDManagerMixin() { unregister_id(); }

private:
  //! Remove the object's map entry if the entry still refers to it
  void unregister_id()
  {
    auto& map = Derived::id_map();
    auto it = map.find(id_);
    if (it != map.end() && it->second == index_) {
      map.erase(it);
    }
  }

  int32_t id_ {C_NONE}; //!< Unique ID
  int32_t index_;       //!< Index in the registry
};

} // namespace openmc

#endif // OPENMC_ID_MANAGER_H
