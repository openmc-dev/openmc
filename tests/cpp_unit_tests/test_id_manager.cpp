#include <cstdio>
#include <string_view>
#include <unordered_map>
#include <utility>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <pugixml.hpp>

#include "openmc/hdf5_interface.h"
#include "openmc/id_manager.h"
#include "openmc/memory.h"
#include "openmc/vector.h"

using namespace openmc;

//==============================================================================
// A minimal ID-managed class with its own registry, so these tests do not
// depend on or modify any global model state
//==============================================================================

struct Widget;

vector<unique_ptr<Widget>> widgets;
std::unordered_map<int32_t, int32_t> widget_map;

struct Widget : public IDManagerMixin<Widget> {
  static auto& id_registry() { return widgets; }
  static auto& id_map() { return widget_map; }
  static constexpr std::string_view id_name {"widget"};
};

//! Construct a widget, append it to the registry, and return it
Widget& add_widget(int32_t id = C_NONE)
{
  widgets.push_back(make_unique<Widget>());
  auto& w = *widgets.back();
  w.set_id(id);
  return w;
}

//! Remove all widgets and their map entries
void clear_widgets()
{
  widgets.clear();
  widget_map.clear();
}

TEST_CASE("Index comes from the registry size at construction")
{
  clear_widgets();
  auto& a = add_widget(10);
  auto& b = add_widget(20);
  REQUIRE(a.index() == 0);
  REQUIRE(b.index() == 1);
  clear_widgets();
}

TEST_CASE("set_id registers the object in its map")
{
  clear_widgets();
  auto& w = add_widget(7);
  REQUIRE(w.id() == 7);
  REQUIRE(widget_map.at(7) == w.index());
  clear_widgets();
}

TEST_CASE("Automatic IDs follow the largest ID in use")
{
  clear_widgets();
  REQUIRE(add_widget().id() == 1);
  add_widget(10);
  REQUIRE(add_widget().id() == 11);
  clear_widgets();
}

TEST_CASE("Changing an ID removes the old map entry")
{
  clear_widgets();
  auto& w = add_widget(3);
  w.set_id(4);
  REQUIRE(widget_map.count(3) == 0);
  REQUIRE(widget_map.at(4) == w.index());

  // Reassigning the same ID is allowed
  REQUIRE_NOTHROW(w.set_id(4));
  REQUIRE(widget_map.at(4) == w.index());
  clear_widgets();
}

TEST_CASE("Invalid and duplicate IDs are rejected without side effects")
{
  clear_widgets();
  auto& a = add_widget(1);
  auto& b = add_widget(2);

  REQUIRE_THROWS_WITH(b.set_id(1), "Another widget already uses ID 1");
  REQUIRE_THROWS_WITH(b.set_id(-5), "Invalid widget ID: -5");

  // Neither object nor the map changed
  REQUIRE(a.id() == 1);
  REQUIRE(b.id() == 2);
  REQUIRE(widget_map.size() == 2);
  REQUIRE(widget_map.at(1) == a.index());
  REQUIRE(widget_map.at(2) == b.index());
  clear_widgets();
}

TEST_CASE("Destroying an object removes only its own map entry")
{
  clear_widgets();
  {
    // A standalone widget registers itself and unregisters when destroyed
    Widget standalone;
    standalone.set_id(5);
    REQUIRE(widget_map.count(5) == 1);
  }
  REQUIRE(widget_map.count(5) == 0);

  // If the map entry was taken over by another object, destroying the
  // original owner must not remove it
  auto stale = make_unique<Widget>();
  stale->set_id(6);
  widget_map[6] = 99;
  stale.reset();
  REQUIRE(widget_map.at(6) == 99);
  clear_widgets();
}

TEST_CASE("Moving an object transfers ownership of its ID")
{
  clear_widgets();
  Widget original;
  original.set_id(8);
  int32_t index = original.index();

  Widget moved {std::move(original)};
  REQUIRE(moved.id() == 8);
  REQUIRE(moved.index() == index);
  REQUIRE(original.id() == C_NONE);

  // Destroying the moved-from object must leave the entry in place
  {
    Widget sink {std::move(original)};
  }
  REQUIRE(widget_map.at(8) == index);
  clear_widgets();
}

TEST_CASE("read_id reads and registers the ID from XML")
{
  clear_widgets();
  pugi::xml_document doc;
  doc.load_string(R"(<widget id="42"/>)");

  widgets.push_back(make_unique<Widget>());
  auto& w = *widgets.back();
  w.read_id(doc.child("widget"));
  REQUIRE(w.id() == 42);
  REQUIRE(widget_map.at(42) == w.index());
  clear_widgets();
}

TEST_CASE("HDF5 groups are named after the type and ID")
{
  clear_widgets();
  auto& w = add_widget(3);

  hid_t file = file_open("test_id_manager.h5", 'w');
  hid_t group = w.create_id_group(file);
  close_group(group);
  REQUIRE(object_exists(file, "widget 3"));

  group = w.open_id_group(file);
  REQUIRE(group >= 0);
  close_group(group);
  file_close(file);

  std::remove("test_id_manager.h5");
  clear_widgets();
}
