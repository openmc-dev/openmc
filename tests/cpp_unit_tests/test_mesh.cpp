#include <cstdio>
#include <filesystem>
#include <iostream>
#include <string>
#include <utility>

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <pugixml.hpp>

#include "openmc/hdf5_interface.h"
#include "openmc/mesh.h"
#include "openmc/xdg.h"

#ifdef OPENMC_XDG_ENABLED
#include "xdg/config.h"
#endif

using namespace openmc;

#ifdef OPENMC_XDG_ENABLED
TEST_CASE("XDG surface bins include every element face")
{
  const auto mesh_dir = std::filesystem::path(__FILE__).parent_path() /
                        "../regression_tests/unstructured_mesh";
  for (const std::string library : {"moab", "libmesh"}) {
    auto backend =
      library == "moab" ? xdg::MeshLibrary::MOAB : xdg::MeshLibrary::LIBMESH;
    if (!xdg::XDGConfig::config().mesh_manager_enabled(backend))
      continue;

    for (auto [filename, expected] : {std::pair {"test_mesh_tets.e", 48000},
           std::pair {"test_mesh_hexes.e", 6000}}) {
      DYNAMIC_SECTION(library << " " << filename)
      {
        pugi::xml_document doc;
        auto node = doc.append_child("mesh");
        node.append_attribute("id") = 1;
        node.append_child("filename").text() =
          (mesh_dir / filename).string().c_str();
        node.append_child("library").text() = library.c_str();
        XDGMesh mesh(node);
        CHECK(mesh.n_surface_bins() == expected);

        // Wrapping an initialized instance must also populate the cache,
        // without loading a file or initializing the mesh manager again.
        XDGMesh external(mesh.xdg_instance());
        CHECK(external.n_surface_bins() == expected);
      }
    }
  }
}
#endif

TEST_CASE("Test mesh hdf5 roundtrip - regular")
{
  // The XML data as a string
  std::string xml_string = R"(
        <mesh id="1">
            <dimension>3 4 5</dimension>
            <lower_left>-2 -3 -5</lower_left>
            <upper_right>2 3 5</upper_right>
       </mesh>
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("mesh");

  auto mesh = RegularMesh(root);

  hid_t file_id = file_open("mesh.h5", 'w');

  mesh.to_hdf5(file_id);

  file_close(file_id);

  hid_t file_id2 = file_open("mesh.h5", 'r');

  hid_t group = open_group(file_id2, "mesh 1");

  auto mesh2 = RegularMesh(group);

  file_close(file_id2);

  remove("mesh.h5");

  REQUIRE(mesh2.shape_ == mesh.shape_);

  REQUIRE(mesh2.lower_left() == mesh.lower_left());

  REQUIRE(mesh2.upper_right() == mesh.upper_right());
}

TEST_CASE("Test mesh hdf5 roundtrip - rectilinear")
{
  // The XML data as a string
  std::string xml_string = R"(
        <mesh id="1" type="rectilinear">
            <x_grid>0.0 1.0 5.0 10.0</x_grid>
            <y_grid>-10.0 -5.0 0.0</y_grid>
            <z_grid>-100.0 0.0 100.0</z_grid>
        </mesh>
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("mesh");

  auto mesh = RectilinearMesh(root);

  hid_t file_id = file_open("mesh.h5", 'w');

  mesh.to_hdf5(file_id);

  file_close(file_id);

  hid_t file_id2 = file_open("mesh.h5", 'r');

  hid_t group = open_group(file_id2, "mesh 1");

  auto mesh2 = RectilinearMesh(group);

  file_close(file_id2);

  remove("mesh.h5");

  REQUIRE(mesh2.shape_ == mesh.shape_);

  REQUIRE(mesh2.grid_ == mesh.grid_);
}

TEST_CASE("Test mesh hdf5 roundtrip - cylindrical")
{
  // The XML data as a string
  std::string xml_string = R"(
        <mesh id="1" type="cylindrical">
            <r_grid>0.1 0.2 0.5 1.0</r_grid>
            <phi_grid>0.0 6.283185307179586</phi_grid>
            <z_grid>0.1 0.2 0.4 0.6 1.0</z_grid>
            <origin>0 0 0</origin>
        </mesh>
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("mesh");

  auto mesh = CylindricalMesh(root);

  hid_t file_id = file_open("mesh.h5", 'w');

  mesh.to_hdf5(file_id);

  file_close(file_id);

  hid_t file_id2 = file_open("mesh.h5", 'r');

  hid_t group = open_group(file_id2, "mesh 1");

  auto mesh2 = CylindricalMesh(group);

  file_close(file_id2);

  remove("mesh.h5");

  REQUIRE(mesh2.shape_ == mesh.shape_);

  REQUIRE(mesh2.grid_ == mesh.grid_);
}

TEST_CASE("Test mesh hdf5 roundtrip - spherical")
{
  // The XML data as a string
  std::string xml_string = R"(
        <mesh id="1" type="spherical">
            <r_grid>0.1 0.2 0.5 1.0</r_grid>
            <theta_grid>0.0 3.141592653589793</theta_grid>
            <phi_grid>0.0 6.283185307179586</phi_grid>
            <origin>0.0 0.0 0.0</origin>
        </mesh>'
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("mesh");

  auto mesh = SphericalMesh(root);

  hid_t file_id = file_open("mesh.h5", 'w');

  mesh.to_hdf5(file_id);

  file_close(file_id);

  hid_t file_id2 = file_open("mesh.h5", 'r');

  hid_t group = open_group(file_id2, "mesh 1");

  auto mesh2 = SphericalMesh(group);

  file_close(file_id2);

  remove("mesh.h5");

  REQUIRE(mesh2.shape_ == mesh.shape_);

  REQUIRE(mesh2.grid_ == mesh.grid_);
}

TEST_CASE("Test multiple meshes HDF5 roundtrip - spherical")
{
  // The XML data as a string
  std::string xml_string = R"(
        <meshes>
        <mesh id="1" type="spherical">
            <r_grid>0.1 0.2 0.5 1.0</r_grid>
            <theta_grid>0.0 3.141592653589793</theta_grid>
            <phi_grid>0.0 6.283185307179586</phi_grid>
            <origin>0.0 0.0 0.0</origin>
        </mesh>
         <mesh id="2">
            <dimension>3 4 5</dimension>
            <lower_left>-2 -3 -5</lower_left>
            <upper_right>2 3 5</upper_right>
       </mesh>
       </meshes>
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("meshes");

  read_meshes(root);

  const auto spherical_mesh_xml =
    dynamic_cast<SphericalMesh*>(model::meshes[0].get());
  const auto regular_mesh_xml =
    dynamic_cast<RegularMesh*>(model::meshes[1].get());

  hid_t file_id = file_open("meshes.h5", 'w');

  hid_t root_group = create_group(file_id, "root");

  open_group(file_id, "root");

  meshes_to_hdf5(root_group);

  close_group(root_group);

  file_close(file_id);

  hid_t file_id2 = file_open("meshes.h5", 'r');

  hid_t root_group_read = open_group(file_id2, "root");

  hid_t mesh_group_read = open_group(root_group_read, "meshes");

  read_meshes(mesh_group_read);

  // increment mesh IDs to avoid collision during read
  for (auto& mesh : model::meshes) {
    mesh->set_id(mesh->id() + 10);
  }

  const auto spherical_mesh_hdf5 = dynamic_cast<SphericalMesh*>(
    model::meshes[model::mesh_map[spherical_mesh_xml->id_]].get());
  const auto regular_mesh_hdf5 = dynamic_cast<RegularMesh*>(
    model::meshes[model::mesh_map[regular_mesh_xml->id_]].get());

  remove("meshes.h5");

  REQUIRE(spherical_mesh_hdf5->shape_ == spherical_mesh_xml->shape_);
  REQUIRE(spherical_mesh_hdf5->grid_ == spherical_mesh_xml->grid_);

  REQUIRE(regular_mesh_hdf5->shape_ == regular_mesh_xml->shape_);
  REQUIRE(regular_mesh_hdf5->lower_left() == regular_mesh_xml->lower_left());
  REQUIRE(regular_mesh_hdf5->upper_right() == regular_mesh_xml->upper_right());
}

TEST_CASE("Test get_index_in_direction - regular")
{
  // The XML data as a string
  std::string xml_string = R"(
        <mesh id="1">
            <dimension>2 1 1</dimension>
            <lower_left>-2 -2 -2</lower_left>
            <upper_right>2 2 2</upper_right>
       </mesh>
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("mesh");

  auto mesh = RegularMesh(root);

  REQUIRE(mesh.get_index_in_direction(-4.1, 0) == 0);
  REQUIRE(mesh.get_index_in_direction(-4.0, 0) == 0);
  REQUIRE(mesh.get_index_in_direction(-3.9, 0) == 0);

  REQUIRE(mesh.get_index_in_direction(-2.1, 0) == 0);
  REQUIRE(mesh.get_index_in_direction(-2.0, 0) == 1); // lower left
  REQUIRE(mesh.get_index_in_direction(-1.9, 0) == 1);

  REQUIRE(mesh.get_index_in_direction(-0.1, 0) == 1);
  REQUIRE(mesh.get_index_in_direction(0.0, 0) == 1);
  REQUIRE(mesh.get_index_in_direction(0.1, 0) == 2);

  REQUIRE(mesh.get_index_in_direction(1.9, 0) == 2);
  REQUIRE(mesh.get_index_in_direction(2.0, 0) == 2); // upper right
  REQUIRE(mesh.get_index_in_direction(2.1, 0) == 3);

  REQUIRE(mesh.get_index_in_direction(3.9, 0) == 3);
  REQUIRE(mesh.get_index_in_direction(4.0, 0) == 3);
  REQUIRE(mesh.get_index_in_direction(4.1, 0) == 3);
}

TEST_CASE("Test get_index_in_direction - rectilinear")
{
  // The XML data as a string
  std::string xml_string = R"(
        <mesh id="1" type="rectilinear">
            <x_grid>-1.0 0.0 2.0</x_grid>
            <y_grid>-1.0 1.0</y_grid>
            <z_grid>-1.0 1.0</z_grid>
        </mesh>
    )";

  // Create a pugixml document object
  pugi::xml_document doc;

  // Load the XML from the string
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());

  pugi::xml_node root = doc.child("mesh");

  auto mesh = RectilinearMesh(root);

  REQUIRE(mesh.get_index_in_direction(-5.0, 0) == 0);

  REQUIRE(mesh.get_index_in_direction(-1.1, 0) == 0);
  REQUIRE(mesh.get_index_in_direction(-1.0, 0) == 1); // lower left
  REQUIRE(mesh.get_index_in_direction(-0.9, 0) == 1);

  REQUIRE(mesh.get_index_in_direction(1.9, 0) == 2);
  REQUIRE(mesh.get_index_in_direction(2.0, 0) == 2); // upper right
  REQUIRE(mesh.get_index_in_direction(2.1, 0) == 3);

  REQUIRE(mesh.get_index_in_direction(5.0, 0) == 3);
}

TEST_CASE("Test regular mesh ray tracing from outside")
{
  std::string xml_string = R"(
        <mesh id="1">
            <dimension>2 1 1</dimension>
            <lower_left>-2 -2 -2</lower_left>
            <upper_right>2 2 2</upper_right>
       </mesh>
    )";

  pugi::xml_document doc;
  pugi::xml_parse_result result = doc.load_string(xml_string.c_str());
  auto mesh = RegularMesh(doc.child("mesh"));

  vector<int> bins;
  vector<double> lengths;

  mesh.bins_crossed(Position {-6.0, 0.0, 0.0}, Position {6.0, 0.0, 0.0},
    Direction {1.0, 0.0, 0.0}, bins, lengths);

  REQUIRE(bins == vector<int> {0, 1});
  REQUIRE(lengths.size() == 2);
  REQUIRE(lengths[0] == Catch::Approx(1.0 / 6.0));
  REQUIRE(lengths[1] == Catch::Approx(1.0 / 6.0));

  bins.clear();
  lengths.clear();

  mesh.bins_crossed(Position {6.0, 0.0, 0.0}, Position {-6.0, 0.0, 0.0},
    Direction {-1.0, 0.0, 0.0}, bins, lengths);

  REQUIRE(bins == vector<int> {1, 0});
  REQUIRE(lengths.size() == 2);
  REQUIRE(lengths[0] == Catch::Approx(1.0 / 6.0));
  REQUIRE(lengths[1] == Catch::Approx(1.0 / 6.0));
}

TEST_CASE("Test cylindrical mesh surface_bins_crossed incoming faces")
{
  // Surface bin layout per element (12 bins):
  //   4*k + 0: min outward, 4*k + 1: min inward,
  //   4*k + 2: max outward, 4*k + 3: max inward
  // with k = 0 (r), 1 (phi), 2 (z).
  std::string xml_string = R"(
        <mesh id="1" type="cylindrical">
            <r_grid>0.0 0.2286 0.4572</r_grid>
            <phi_grid>0.0 6.283185307179586</phi_grid>
            <z_grid>-1.0 1.0</z_grid>
            <origin>0 0 0</origin>
        </mesh>
    )";

  pugi::xml_document doc;
  REQUIRE(doc.load_string(xml_string.c_str()));
  auto mesh = CylindricalMesh(doc.child("mesh"));
  const Direction ux {1.0, 0.0, 0.0};

  vector<int> bins;

  // Outside entry, misses inner shell:
  //   e2 (bin 1): r-max in (15), r-max out (14)
  mesh.surface_bins_crossed(
    Position {-2.0, 0.35, 0.0}, Position {2.0, 0.35, 0.0}, ux, bins);
  REQUIRE(bins == vector<int> {15, 14});

  // Outside entry, crosses inner shell (bin 0):
  //   e2 r-max in (15), e2 r-min out (12), e1 r-max in (3),
  //   e1 r-max out (2), e2 r-min in (13), e2 r-max out (14)
  bins.clear();
  mesh.surface_bins_crossed(
    Position {-2.0, 0.10, 0.0}, Position {2.0, 0.10, 0.0}, ux, bins);
  REQUIRE(bins == vector<int> {15, 12, 3, 2, 13, 14});

  // Starts inside e2, crosses inner shell:
  bins.clear();
  mesh.surface_bins_crossed(
    Position {-0.35, 0.05, 0.0}, Position {2.0, 0.05, 0.0}, ux, bins);
  REQUIRE(bins == vector<int> {12, 3, 2, 13, 14});

  // Starts inside e2, misses inner shell:
  bins.clear();
  mesh.surface_bins_crossed(
    Position {-0.30, 0.25, 0.0}, Position {2.0, 0.25, 0.0}, ux, bins);
  REQUIRE(bins == vector<int> {14});

  // Unreachable phi faces after entry (Q2 -> Q1 along +x):
  // Neither phi face of Q1 is reachable again, so both return INFTY.
  std::string phi_xml = R"(
        <mesh id="2" type="cylindrical">
            <r_grid>0.0 2.0</r_grid>
            <phi_grid>0.0 1.5707963267948966 3.141592653589793 4.71238898038469 6.283185307179586</phi_grid>
            <z_grid>-1.0 1.0</z_grid>
            <origin>0 0 0</origin>
        </mesh>
    )";
  REQUIRE(doc.load_string(phi_xml.c_str()));
  auto phi_mesh = CylindricalMesh(doc.child("mesh"));

  // Q2 (bin 1) phi-min out (16), Q1 (bin 0) phi-max in (7), r-max out (2)
  bins.clear();
  phi_mesh.surface_bins_crossed(
    Position {-0.5, 0.5, 0.0}, Position {3.0, 0.5, 0.0}, ux, bins);
  REQUIRE(bins == vector<int> {16, 7, 2});

  // Periodic wrap Q4 (bin 3) -> Q1 (bin 0) moving +y across phi = 0 / 2*pi:
  //   Q4 phi-max out (42) -> Q1 phi-min in (5) -> r-max out (2)
  bins.clear();
  phi_mesh.surface_bins_crossed(Position {0.5, -0.5, 0.0},
    Position {0.5, 3.0, 0.0}, Direction {0.0, 1.0, 0.0}, bins);
  REQUIRE(bins == vector<int> {42, 5, 2});
}

TEST_CASE("Test cylindrical mesh surface_bins_crossed hollow bore entry")
{
  // Entry from inside an inner void bore (r < r_min) crosses r-min inward.
  std::string xml_string = R"(
        <mesh id="1" type="cylindrical">
            <r_grid>0.5 1.0</r_grid>
            <phi_grid>0.0 6.283185307179586</phi_grid>
            <z_grid>-1.0 1.0</z_grid>
            <origin>0 0 0</origin>
        </mesh>
    )";
  pugi::xml_document doc;
  REQUIRE(doc.load_string(xml_string.c_str()));
  auto mesh = CylindricalMesh(doc.child("mesh"));

  vector<int> bins;
  mesh.surface_bins_crossed(Position {0.0, 0.0, 0.0}, Position {2.0, 0.0, 0.0},
    Direction {1.0, 0.0, 0.0}, bins);
  // r-min in (1), r-max out (2)
  REQUIRE(bins == vector<int> {1, 2});
}

TEST_CASE("Test spherical mesh surface_bins_crossed incoming faces")
{
  std::string xml_string = R"(
        <mesh id="1" type="spherical">
            <r_grid>0.0 0.5 1.0</r_grid>
            <theta_grid>0.0 0.7853981633974483 1.5707963267948966 3.141592653589793</theta_grid>
            <phi_grid>0.0 6.283185307179586</phi_grid>
            <origin>0 0 0</origin>
        </mesh>
    )";
  pugi::xml_document doc;
  REQUIRE(doc.load_string(xml_string.c_str()));
  auto mesh = SphericalMesh(doc.child("mesh"));
  const Direction ux {1.0, 0.0, 0.0};

  // Element (r=2, theta=2, phi=1): bin = 1*2 + 1 = 3.
  // Outside chord missing inner shell: r-max in (39), r-max out (38).
  vector<int> bins;
  mesh.surface_bins_crossed(
    Position {-2.0, 0.75, 0.0}, Position {2.0, 0.75, 0.0}, ux, bins);
  REQUIRE(bins == vector<int> {39, 38});

  // Cone double-crossing: starts in (r=2, theta=2) [bin 3], crosses theta=pi/4
  // into (r=2, theta=1) [bin 1], and exits back through theta=pi/4 into bin 3.
  //   bin 3 theta-min out (40), bin 1 theta-max in (19),
  //   bin 1 theta-max out (18), bin 3 theta-min in (41), bin 3 r-max out (38)
  bins.clear();
  mesh.surface_bins_crossed(
    Position {-0.7, 0.2, 0.6}, Position {2.0, 0.2, 0.6}, ux, bins);
  REQUIRE(bins == vector<int> {40, 19, 18, 41, 38});
}
