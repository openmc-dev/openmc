#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "openmc/cell.h"
#include "openmc/surface.h"

#include <pugixml.hpp>

namespace {

// Helper class to set up and tear down test surfaces
class SurfaceFixture {
public:
  SurfaceFixture()
  {
    pugi::xml_document doc;
    pugi::xml_node surf_node = doc.append_child("surface");
    surf_node.set_name("surface");
    surf_node.append_attribute("id") = "0";
    surf_node.append_attribute("type") = "x-plane";
    surf_node.append_attribute("coeffs") = "1";

    for (int i = 1; i < 10; ++i) {
      surf_node.attribute("id") = i;
      openmc::model::surfaces.push_back(
        std::make_unique<openmc::SurfaceXPlane>(surf_node));
      openmc::model::surface_map[i] = i - 1;
    }
  }

  ~SurfaceFixture()
  {
    openmc::model::surfaces.clear();
    openmc::model::surface_map.clear();
  }
};

// Helper class for testing multiple intersections with the same surface
class MultiIntersectionFixture {
public:
  MultiIntersectionFixture()
  {
    pugi::xml_document doc;

    auto plane = doc.append_child("surface");
    plane.append_attribute("id") = 1;
    plane.append_attribute("type") = "x-plane";
    plane.append_attribute("coeffs") = "5";
    openmc::model::surfaces.push_back(
      std::make_unique<openmc::SurfaceXPlane>(plane));
    openmc::model::surface_map[1] = 0;

    auto sphere = doc.append_child("surface");
    sphere.append_attribute("id") = 2;
    sphere.append_attribute("type") = "sphere";
    sphere.append_attribute("coeffs") = "5 0 0 1";
    openmc::model::surfaces.push_back(
      std::make_unique<openmc::SurfaceSphere>(sphere));
    openmc::model::surface_map[2] = 1;
  }

  ~MultiIntersectionFixture()
  {
    openmc::model::surfaces.clear();
    openmc::model::surface_map.clear();
  }
};

// Helper class for testing coincident surfaces with different representations
class CoincidentSurfaceFixture {
public:
  CoincidentSurfaceFixture()
  {
    pugi::xml_document doc;

    auto cylinder = doc.append_child("surface");
    cylinder.append_attribute("id") = 1;
    cylinder.append_attribute("type") = "z-cylinder";
    cylinder.append_attribute("coeffs") = "0 0 499.0000001";
    openmc::model::surfaces.push_back(
      std::make_unique<openmc::SurfaceZCylinder>(cylinder));
    openmc::model::surface_map[1] = 0;

    auto quadric = doc.append_child("surface");
    quadric.append_attribute("id") = 2;
    quadric.append_attribute("type") = "quadric";
    quadric.append_attribute("coeffs") =
      "1 1 7.498798913309288e-33 -7.498798913309288e-33 "
      "-1.2246467991473532e-16 -1.2246467991473532e-16 0 0 0 "
      "-249001.00009980003";
    openmc::model::surfaces.push_back(
      std::make_unique<openmc::SurfaceQuadric>(quadric));
    openmc::model::surface_map[2] = 1;
  }

  ~CoincidentSurfaceFixture()
  {
    openmc::model::surfaces.clear();
    openmc::model::surface_map.clear();
  }
};

// Helper class for surfaces given by type and coefficients, keeping their IDs
class GeneralSurfaceFixture {
public:
  template<typename T>
  void add(int id, const char* coeffs)
  {
    pugi::xml_document doc;
    auto node = doc.append_child("surface");
    node.append_attribute("id") = id;
    node.append_attribute("coeffs") = coeffs;
    openmc::model::surface_map[id] = openmc::model::surfaces.size();
    openmc::model::surfaces.push_back(std::make_unique<T>(node));
  }

  //! Signed index plus one of a surface, as Region::distance returns it
  static int32_t token(int id)
  {
    int32_t i = openmc::model::surface_map.at(std::abs(id)) + 1;
    return id < 0 ? -i : i;
  }

  ~GeneralSurfaceFixture()
  {
    openmc::model::surfaces.clear();
    openmc::model::surface_map.clear();
  }
};

} // anonymous namespace

TEST_CASE("Test region simplification")
{
  SurfaceFixture fixture;

  SECTION("Original bug case from issue #3685")
  {
    // Input: "-1 2 (-3 4) | (-5 6)" was being incorrectly interpreted
    auto region = openmc::Region("(-1 2 (-3 4) | (-5 6))", 0);
    REQUIRE(region.str() == " ( ( -1 2 ( -3 4 ) ) | ( -5 6 ) )");
  }

  SECTION("Simple union - no extra parentheses needed")
  {
    auto region = openmc::Region("1 | 2", 0);
    REQUIRE(region.str() == " 1 | 2");
  }

  SECTION("Intersection then union")
  {
    // Intersection should have higher precedence, so (1 2) grouped
    auto region = openmc::Region("1 2 | 3", 0);
    REQUIRE(region.str() == " ( 1 2 ) | 3");
  }

  SECTION("Union then intersection")
  {
    // The (2 3) intersection should be grouped
    auto region = openmc::Region("1 | 2 3", 0);
    REQUIRE(region.str() == " 1 | ( 2 3 )");
  }

  SECTION("Nested parentheses preserved")
  {
    // These parentheses are meaningful and should be preserved
    auto region = openmc::Region("(1 | 2) (3 | 4)", 0);
    REQUIRE(region.str() == " ( 1 | 2 ) ( 3 | 4 )");
  }

  SECTION("Deep nesting")
  {
    auto region = openmc::Region("((1 2) | (3 4)) 5", 0);
    REQUIRE(region.str() == " ( ( 1 2 ) | ( 3 4 ) ) 5");
  }

  SECTION("Multiple unions")
  {
    auto region = openmc::Region("1 | 2 | 3", 0);
    REQUIRE(region.str() == " 1 | 2 | 3");
  }

  SECTION("Multiple intersections")
  {
    auto region = openmc::Region("1 2 3", 0);
    // Simple cell - no operators in output
    REQUIRE(region.str() == " 1 2 3");
  }

  SECTION("Complex mixed expression")
  {
    auto region = openmc::Region("1 2 | 3 4 | 5 6", 0);
    REQUIRE(region.str() == " ( 1 2 ) | ( 3 4 ) | ( 5 6 )");
  }
}

TEST_CASE("Find boundary after virtual surface crossings")
{
  MultiIntersectionFixture fixture;
  openmc::Region region("-1 | -2", 0);

  SECTION("Starting inside the region")
  {
    // Along +x from x=1, entering the sphere at x=4 is virtual because x < 5.
    // Crossing the plane at x=5 is also virtual because the point is inside
    // the sphere. Exiting the sphere at x=6 is the first true boundary.
    auto [distance, surface] =
      region.distance({1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0);

    REQUIRE(distance == Catch::Approx(5.0));
    REQUIRE(surface == 2);
  }

  SECTION("Starting outside the region")
  {
    // Along -x from x=7, entering the sphere at x=6 is the first boundary.
    auto [distance, surface] =
      region.distance({7.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, 0);

    REQUIRE(distance == Catch::Approx(1.0));
    REQUIRE(surface == -2);
  }

  SECTION("Starting on a curved surface")
  {
    // Start on the sphere and travel obliquely through it. The plane crossing
    // is virtual, and accumulated roundoff must not cause the sphere exit to
    // be classified as another virtual crossing.
    auto [distance, surface] =
      region.distance({4.2, 0.6, 0.0}, {1.0, 0.0, 0.0}, -2);

    REQUIRE(distance == Catch::Approx(1.6));
    REQUIRE(surface == 2);
  }
}

TEST_CASE("Ignore roundoff-scale virtual surface crossings")
{
  CoincidentSurfaceFixture fixture;

  // These two surfaces describe effectively coincident cylinders, but the
  // small rotation in the general quadric causes their calculated
  // intersections to differ by roundoff. The nearby quadric intersection is
  // virtual and the next meaningful crossing is on the far side of the
  // cylinders.
  openmc::Region region("1 | -2", 0);
  auto [distance, surface] = region.distance(
    {-427.64056354508085, -257.1469395319449, -20.851278766740666},
    {0.8131471271523302, -0.39377148555937275, 0.4286441026822566}, -1);

  REQUIRE(distance == Catch::Approx(603.9161175466262));
  REQUIRE(surface == 1);
}

TEST_CASE("Find an exit just past a virtual surface crossing")
{
  GeneralSurfaceFixture f;

  SECTION("Plane tangent to a cylinder")
  {
    // A wall between the cylinders r = 1 (3) and r = 2 (4), less the corner
    // x < 1, y < 0, z < 0. The plane x = 1 (1) is tangent to cylinder 3 on the
    // plane y = 0 (2). Above z = 0 neither plane bounds the region, so the ray
    // crosses them virtually, passing about 1e-6 from the line where they meet,
    // and then enters cylinder 3 within 1e-12 of crossing plane 1, leaving the
    // region.
    f.add<openmc::SurfaceXPlane>(1, "1.0");
    f.add<openmc::SurfaceYPlane>(2, "0.0");
    f.add<openmc::SurfaceZCylinder>(3, "0.0 0.0 1.0");
    f.add<openmc::SurfaceZCylinder>(4, "0.0 0.0 2.0");
    f.add<openmc::SurfaceZPlane>(5, "0.0");
    openmc::Region region("-4 3 (1 | 2 | 5)", 0);

    auto [distance, surface] = region.distance(
      {1.3, 0.4, 1.0}, {-0.5999990400011042, -0.800000719998272, 0.0}, 0);

    REQUIRE(distance == Catch::Approx(0.5000008000011933));
    REQUIRE(surface == f.token(-3));
  }

  SECTION("Two exits just past a virtual crossing")
  {
    // The planes x = 4e-13 (2) and x = 8e-13 (3), written with large
    // coefficients so that their tolerances stay small, both lie less than
    // FP_COINCIDENT past the virtual crossing of x = 0 (1), and crossing either
    // leaves the region. The nearer one is the boundary, whichever the region
    // lists first.
    f.add<openmc::SurfaceXPlane>(1, "0.0");
    f.add<openmc::SurfacePlane>(2, "1000000 0 0 0.0000004");
    f.add<openmc::SurfacePlane>(3, "1000000 0 0 0.0000008");
    openmc::Region region("(-3 -2) | (-1 -2)", 0);

    auto [distance, surface] =
      region.distance({-1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 0);

    REQUIRE(distance == Catch::Approx(1.0));
    REQUIRE(surface == f.token(2));
  }

  SECTION("Sphere, cylinder and torus meeting on a circle")
  {
    // The surfaces and ray from issue #4223: below z = 0 and inside the
    // cylinder r = 73.66, either inside the sphere and the cylinder
    // r = 68.958, or inside the torus and outside that cylinder. The three
    // surfaces meet on one circle. The ray passes about 4.25e-6 cm from it,
    // crossing the cylinder and the torus virtually and then leaving the
    // sphere within 1e-12 cm.
    f.add<openmc::SurfacePlane>(1, "0 -1.2246467991473532e-16 -1 0");
    f.add<openmc::SurfaceQuadric>(2, "1 1 0 0 0 0 0 0 0 -5425.7955999999995");
    f.add<openmc::SurfaceSphere>(
      3, "0 1.4986392655443575e-14 122.37318274850907 147.32");
    f.add<openmc::SurfaceQuadric>(4, "1 1 0 0 0 0 0 0 0 -4755.246845450428");
    f.add<openmc::SurfaceZTorus>(5, "0 0 0 64.82079999999999 8.8392 8.8392");
    openmc::Region region("1 -2 ((-3 -4) | (-5 4))", 0);

    auto [distance, surface] = region.distance(
      {-58.611737850111304, 37.75461952261138, -6.016653145582692},
      {0.6005417828370764, 0.36010250709830244, -0.7139157873645763}, 0);

    REQUIRE(distance == Catch::Approx(2.5134641491391148));
    REQUIRE(surface == f.token(3));
  }
}
