//! \file id_manager.h
//! \brief Mixin providing a unique, user-facing integer ID

#ifndef OPENMC_ID_MANAGER_H
#define OPENMC_ID_MANAGER_H

#include <cstdint>
#include <string>
#include <unordered_map>

#include "openmc/constants.h"
#include "openmc/hdf5_interface.h"
#include "openmc/xml_interface.h"

namespace openmc {

//==============================================================================
//! Mixin that gives a model object a unique, user-facing integer ID and records
//! the object's position in its global container.
//!
//! This is the C++ counterpart of the Python IDManagerMixin. Classes that keep
//! a global ID-to-index map provide their own set_id() that calls
//! assign_unique_id() with that map.
//==============================================================================

class IDManagerMixin {
public:
  //! Get the unique ID of the object
  //! \return Unique ID
  int32_t id() const { return id_; }

  //! Assign the ID of the object
  //! The base implementation does not update any ID-to-index map.
  //! \param[in] id  ID to assign
  virtual void set_id(int32_t id) { id_ = id; }

  //! Get the index of the object in its global container
  //! \return Index, or C_NONE if it has not been set
  int32_t index() const { return index_; }

  //! Set the index of the object in its global container
  //! \param[in] index  Index to assign
  void set_index(int32_t index) { index_ = index; }

  //! Create an HDF5 group for the object named "<name> <id>"
  //! \param[in] parent  Parent group
  //! \param[in] name    Object type name, e.g. "cell"
  //! \return Handle of the new group
  hid_t create_id_group(hid_t parent, const std::string& name) const;

  //! Open an existing HDF5 group for the object named "<name> <id>"
  //! \param[in] parent  Parent group
  //! \param[in] name    Object type name, e.g. "cell"
  //! \return Handle of the opened group
  hid_t open_id_group(hid_t parent, const std::string& name) const;

  //! Read the ID from an XML node using the object's set_id() implementation
  //! \param[in] node  XML node containing the ID
  void read_id(pugi::xml_node node);

protected:
  //! Assign a unique ID and keep an ID-to-index map consistent
  //!
  //! The object's index must be set before calling this function. If the
  //! requested ID is C_NONE, the next ID after the largest one in the map is
  //! assigned. On error, the object and the map are left unchanged.
  //!
  //! \param[in] map   Map from ID to index in the global container
  //! \param[in] id    Requested ID, or C_NONE to assign one automatically
  //! \param[in] name  Plural name of the object type, used in error messages
  void assign_unique_id(
    std::unordered_map<int32_t, int32_t>& map, int32_t id, const char* name);

private:
  int32_t id_ {C_NONE};    //!< Unique ID
  int32_t index_ {C_NONE}; //!< Index in the global container
};

} // namespace openmc

#endif // OPENMC_ID_MANAGER_H
