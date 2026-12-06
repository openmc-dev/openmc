//! \file id_manager.h
//! \brief Mixin providing a unique, user-facing integer ID

#ifndef OPENMC_ID_MANAGER_H
#define OPENMC_ID_MANAGER_H

#include <cstdint>
#include <string_view>
#include <unordered_map>

#include "openmc/constants.h"
#include "openmc/hdf5_interface.h"
#include "openmc/xml_interface.h"

namespace openmc {

namespace detail {

using IDMap = std::unordered_map<int32_t, int32_t>;

//! Assign a unique ID to an object and keep its ID-to-index map consistent.
//! If the requested ID is C_NONE, the next ID after the largest one in the map
//! is assigned. Throws std::runtime_error on an invalid or duplicate ID, in
//! which case the object and the map are left unchanged.
void assign_unique_id(IDMap& map, int32_t& current_id, int32_t index,
  int32_t id, std::string_view name);

//! Read the "id" of an XML node and assign it as with assign_unique_id(),
//! calling fatal_error if the ID is missing, invalid, or already in use
void read_xml_id(pugi::xml_node node, IDMap& map, int32_t& current_id,
  int32_t index, std::string_view name);

//! Remove an object's entry from its ID-to-index map if the entry refers to it
void unregister_id(IDMap& map, int32_t id, int32_t index);

hid_t create_id_group(hid_t parent, std::string_view name, int32_t id);
hid_t open_id_group(hid_t parent, std::string_view name, int32_t id);

} // namespace detail

//==============================================================================
//! Mixin that gives a model object a unique, user-facing integer ID and
//! registers it in a global ID-to-index map.
//!
//! This is the C++ counterpart of the Python IDManagerMixin. A class opts in
//! with `class Cell : public IDManagerMixin<Cell>` and provides:
//!
//!   static auto& id_registry();       // global container of the objects
//!   static detail::IDMap& id_map();   // global map from ID to index
//!   static constexpr std::string_view id_name {"cell"};
//!
//! An object's index is taken to be the size of its registry when the object
//! is constructed, so objects must be appended to their registry immediately
//! after construction. An object removes its map entry when destroyed. Objects
//! can be moved but not copied, so that each ID has a single owner.
//==============================================================================

template<typename Derived>
class IDManagerMixin {
public:
  //! Get the unique ID of the object
  int32_t id() const { return id_; }

  //! Assign a unique ID and register the object in its ID-to-index map
  //! \param[in] id  ID to assign, or C_NONE to assign one automatically
  void set_id(int32_t id = C_NONE)
  {
    detail::assign_unique_id(
      Derived::id_map(), id_, index_, id, Derived::id_name);
  }

  //! Get the index of the object in its registry
  int32_t index() const { return index_; }

  //! Read the ID from an XML node and register the object, calling
  //! fatal_error if the ID is missing or already in use
  void read_id(pugi::xml_node node)
  {
    detail::read_xml_id(node, Derived::id_map(), id_, index_, Derived::id_name);
  }

  //! Create an HDF5 group for the object named "<id_name> <id>"
  hid_t create_id_group(hid_t parent) const
  {
    return detail::create_id_group(parent, Derived::id_name, id_);
  }

  //! Open an existing HDF5 group for the object named "<id_name> <id>"
  hid_t open_id_group(hid_t parent) const
  {
    return detail::open_id_group(parent, Derived::id_name, id_);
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
  ~IDManagerMixin() { detail::unregister_id(Derived::id_map(), id_, index_); }

private:
  int32_t id_ {C_NONE}; //!< Unique ID
  int32_t index_;       //!< Index in the registry
};

} // namespace openmc

#endif // OPENMC_ID_MANAGER_H
