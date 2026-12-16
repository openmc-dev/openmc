#include "openmc/geometry.h"
#include "openmc/geometry_aux.h"
#include "openmc/universe.h"
#include "openmc/xdg.h"

using namespace openmc;

void setup_cad_geometry()
{
// Create XDG ptr
#if defined(OPENMC_XDG_TEST_LIBRARY_MOAB)
  std::string filename = "pincell.h5m";
  auto mesh_lib = xdg::MeshLibrary::MOAB;
#elif defined(OPENMC_XDG_TEST_LIBRARY_LIBMESH)
  std::string filename = "pincell-implicit.exo";
  auto mesh_lib = xdg::MeshLibrary::LIBMESH;
#endif

  std::shared_ptr<xdg::XDG> xdg_ptr = xdg::XDG::create(mesh_lib);

  xdg_ptr->mesh_manager()->load_file(filename);
  xdg_ptr->mesh_manager()->init();
  xdg_ptr->mesh_manager()->parse_metadata();

  // Create new XDG universe
  openmc::model::universes.push_back(
    std::make_unique<openmc::XDGUniverse>(xdg_ptr));
  model::universe_map[model::universes.back()->id_] =
    model::universes.size() - 1;

  // Add cells to universes
  openmc::populate_universes();

  // Make sure implicit complement appears last
  auto xdg_univ = dynamic_cast<XDGUniverse*>(model::universes.back().get());
  int n = xdg_univ->cells_.size();
  if (xdg_univ->cells_.back() != xdg_univ->implicit_complement_idx()) {
    fatal_error("Implicit complement cell should appear last in vector of "
                "cells for XDG universe.");
  }

  // Set root universe
  openmc::model::root_universe = openmc::find_root_universe();
}