//! \file id_manager.h
//! \brief Mixin providing a unique, user-facing integer ID

#ifndef OPENMC_ID_MANAGER_H
#define OPENMC_ID_MANAGER_H

#include <cstdint>

#include "openmc/constants.h"

namespace openmc {

//==============================================================================
//! Mixin that gives a model object a unique, user-facing integer ID.
//!
//! This is the C++ counterpart of the Python IDManagerMixin. It only stores the
//! ID; classes that need to keep a global ID-to-index map up to date (e.g.,
//! Material, Tally) provide their own set_id() that calls the one here.
//==============================================================================

class IDManagerMixin {
public:
  //! Get the unique ID of the object
  //! \return Unique ID
  int32_t id() const { return id_; }

  //! Assign the ID of the object
  //! \param[in] id  ID to assign
  void set_id(int32_t id) { id_ = id; }

private:
  int32_t id_ {C_NONE}; //!< Unique ID
};

} // namespace openmc

#endif // OPENMC_ID_MANAGER_H
