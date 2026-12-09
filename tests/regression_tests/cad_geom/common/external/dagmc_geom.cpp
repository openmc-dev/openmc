#include "openmc/dagmc.h"
#include "openmc/error.h"
#include "openmc/geometry.h"
#include "openmc/geometry_aux.h"
#include "openmc/universe.h"

#include "geom_setup.h"

using namespace openmc;

void setup_cad_geometry() {
   // Create DAGMC ptr
  std::string filename = "pincell.h5m";
  std::shared_ptr<moab::DagMC> dag_ptr = std::make_shared<moab::DagMC>();
  moab::ErrorCode rval = dag_ptr->load_file(filename.c_str());
  if (rval != moab::MB_SUCCESS) {
    fatal_error("Failed to load file");
  }

  // Initialize acceleration data structures
  rval = dag_ptr->init_OBBTree();
  if (rval != moab::MB_SUCCESS) {
    fatal_error("Failed to initialize OBB tree");
  }

  // Create new DAGMC universe
  openmc::model::universes.push_back(
    std::make_unique<openmc::DAGUniverse>(dag_ptr));
  model::universe_map[model::universes.back()->id_] =
    model::universes.size() - 1;

  // Add cells to universes
  openmc::populate_universes();

  // Make sure implicit complement appears last
  auto dag_univ = dynamic_cast<DAGUniverse*>(model::universes.back().get());
  int n = dag_univ->cells_.size();
  for (int i = 0; i < n - 1; ++i) {
    if (dag_univ->cells_[i] == dag_univ->implicit_complement_idx()) {
      fatal_error("Implicit complement cell should appear last in vector of "
                  "cells for DAGMC universe.");
    }
  }
  if (dag_univ->cells_.back() != dag_univ->implicit_complement_idx()) {
    fatal_error(
      "Last cell in DAGMC universe is not an implicit complement cell.");
  }

  // Set root universe
  openmc::model::root_universe = openmc::find_root_universe();
  openmc::check_dagmc_root_univ();
}