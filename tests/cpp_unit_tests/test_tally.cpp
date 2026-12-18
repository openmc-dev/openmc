#include "openmc/capi.h"
#include "openmc/error.h"
#include "openmc/particle.h"
#include "openmc/settings.h"
#include "openmc/simulation.h"
#include "openmc/tallies/filter_delayedgroupborn.h"
#include "openmc/tallies/filter_energy.h"
#include "openmc/tallies/filter_legendre.h"
#include "openmc/tallies/filter_lifetime_moment.h"
#include "openmc/tallies/filter_particle.h"
#include "openmc/tallies/filter_sph_harm.h"
#include "openmc/tallies/tally.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <fmt/core.h>
#include <pugixml.hpp>

#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace openmc;

TEST_CASE("Invalid tally nuclide names remain catchable")
{
  Tally* tally = Tally::create();
  REQUIRE_THROWS_WITH(tally->set_nuclides({"not-a-nuclide"}),
    "Could not add nuclide 'not-a-nuclide' to a tally: "
    "Nuclide 'not-a-nuclide' is not present in library.");
}

TEST_CASE("Test add/set_filter")
{
  // create a new tally object
  Tally* tally = Tally::create();

  // create a new particle filter
  Filter* particle_filter = Filter::create("particle");

  // add the particle filter to the tally
  tally->add_filter(particle_filter);

  // the filter should be added to the tally
  REQUIRE(tally->filters().size() == 1);
  REQUIRE(model::filter_map[particle_filter->id()] == tally->filters(0));

  // add the particle filter to the tally again
  tally->add_filter(particle_filter);
  // the tally should have the same number of filters
  REQUIRE(tally->filters().size() == 1);

  // create a cell filter
  Filter* cell_filter = Filter::create("cell");
  tally->add_filter(cell_filter);

  // now the size of the filters should have increased
  REQUIRE(tally->filters().size() == 2);
  REQUIRE(model::filter_map[cell_filter->id()] == tally->filters(1));

  // if we set the filters explicitly there shouldn't be extra filters hanging
  // around
  tally->set_filters({&cell_filter, 1});

  REQUIRE(tally->filters().size() == 1);
  REQUIRE(model::filter_map[cell_filter->id()] == tally->filters(0));

  // set filters again using both filters
  std::vector<Filter*> filters = {cell_filter, particle_filter};
  tally->set_filters(filters);

  REQUIRE(tally->filters().size() == 2);
  REQUIRE(model::filter_map[cell_filter->id()] == tally->filters(0));
  REQUIRE(model::filter_map[particle_filter->id()] == tally->filters(1));

  // set filters with a duplicate filter, should only add the filter to the
  // tally once
  filters = {cell_filter, cell_filter};
  tally->set_filters(filters);
  REQUIRE(tally->filters().size() == 1);
  REQUIRE(model::filter_map[cell_filter->id()] == tally->filters(0));
}

// Regression test for 64-bit tally filter-bin counts (mesh x groups > 2^31).
TEST_CASE("Tally filter-bin count does not overflow 32 bits")
{
  // Two energy filters whose bin counts multiply to 2.5e9, above INT32_MAX.
  constexpr int64_t bins_per_filter = 50000;

  // Only the bin count matters here, so the edge values are an arbitrary ramp.
  std::vector<double> edges(bins_per_filter + 1);
  for (int64_t i = 0; i < bins_per_filter + 1; ++i)
    edges[i] = static_cast<double>(i);

  Tally* tally = Tally::create();
  for (int i = 0; i < 2; ++i) {
    Filter* filter = Filter::create("energy");
    dynamic_cast<EnergyFilter*>(filter)->set_bins(edges);
    tally->add_filter(filter);
  }
  tally->set_strides();

  // set_strides() previously accumulated this product in a 32-bit int.
  REQUIRE(tally->n_filter_bins() == bins_per_filter * bins_per_filter);
  REQUIRE(tally->n_filter_bins() > 2147483647);
}

TEST_CASE("Lifetime moment filter weights are powers of the lifetime")
{
  auto* filter =
    dynamic_cast<LifetimeMomentFilter*>(Filter::create("lifetimemoment"));
  REQUIRE(filter);
  REQUIRE(filter->type_str() == "lifetimemoment");

  // A new filter holds only the zeroth moment
  REQUIRE(filter->order() == 0);
  REQUIRE(filter->n_bins() == 1);

  filter->set_order(3);
  REQUIRE(filter->order() == 3);
  REQUIRE(filter->n_bins() == 4);

  // A negative order is rejected and leaves the filter unchanged
  REQUIRE_THROWS_AS(filter->set_order(-1), std::invalid_argument);
  REQUIRE(filter->n_bins() == 4);

  // Bin n carries the weight tau^n, with tau the time since birth
  Particle p;
  const double tau = 3.0e-5;
  p.lifetime() = tau;
  FilterMatch match;
  filter->get_all_bins(p, TallyEstimator::COLLISION, match);
  REQUIRE(match.bins_ == vector<int> {0, 1, 2, 3});
  REQUIRE(
    match.weights_ == vector<double> {1.0, tau, tau * tau, tau * tau * tau});

  // At birth only the zeroth moment is nonzero
  p.lifetime() = 0.0;
  FilterMatch match_birth;
  filter->get_all_bins(p, TallyEstimator::ANALOG, match_birth);
  REQUIRE(match_birth.weights_ == vector<double> {1.0, 0.0, 0.0, 0.0});
}

TEST_CASE("Lifetime moment filter avoids the track-length estimator")
{
  auto* lifetime_filter = Filter::create("lifetimemoment");
  auto* legendre_filter =
    dynamic_cast<LegendreFilter*>(Filter::create("legendre"));
  legendre_filter->set_order(1);

  // Build a tally from XML with the given filters and estimator element
  auto tally_estimator = [](int32_t id, const std::string& filters,
                           const std::string& estimator) {
    std::string xml = fmt::format(
      "<tally id=\"{}\"><filters>{}</filters><scores>total</scores>{}</tally>",
      id, filters, estimator);
    pugi::xml_document doc;
    REQUIRE(doc.load_string(xml.c_str()));
    Tally tally(doc.child("tally"));
    return tally.estimator_;
  };
  auto lifetime_id = std::to_string(lifetime_filter->id());
  auto both_ids = fmt::format("{} {}", legendre_filter->id(), lifetime_id);

  // The default track-length estimator is replaced by a collision estimator
  REQUIRE(tally_estimator(101, lifetime_id, "") == TallyEstimator::COLLISION);

  // Explicit analog and collision estimators are honored
  REQUIRE(tally_estimator(102, lifetime_id, "<estimator>analog</estimator>") ==
          TallyEstimator::ANALOG);
  REQUIRE(tally_estimator(103, lifetime_id,
            "<estimator>collision</estimator>") == TallyEstimator::COLLISION);

  // An explicit track-length estimator is an error
  REQUIRE_THROWS_AS(
    tally_estimator(104, lifetime_id, "<estimator>tracklength</estimator>"),
    std::runtime_error);

  // An analog estimator required by another filter is kept
  REQUIRE(tally_estimator(105, both_ids, "") == TallyEstimator::ANALOG);
}

TEST_CASE("Run-time tallies with a lifetime moment filter avoid track length")
{
  auto* lifetime_filter = Filter::create("lifetimemoment");
  auto* energy_filter = Filter::create("energy");

  // A tally created at run time keeps its estimator until it is checked
  Tally* tally = Tally::create();
  tally->add_filter(lifetime_filter);
  REQUIRE(tally->estimator_ == TallyEstimator::TRACKLENGTH);
  tally->check_estimator();
  REQUIRE(tally->estimator_ == TallyEstimator::COLLISION);

  // An analog estimator is kept
  Tally* analog = Tally::create();
  analog->add_filter(lifetime_filter);
  analog->estimator_ = TallyEstimator::ANALOG;
  analog->check_estimator();
  REQUIRE(analog->estimator_ == TallyEstimator::ANALOG);

  // check_estimator constrains only volume tallies, so a mesh surface tally is
  // not changed
  Tally* surface = Tally::create();
  surface->add_filter(lifetime_filter);
  surface->type_ = TallyType::MESH_SURFACE;
  surface->check_estimator();
  REQUIRE(surface->estimator_ == TallyEstimator::TRACKLENGTH);

  // Other tallies are not changed
  Tally* other = Tally::create();
  other->add_filter(energy_filter);
  other->check_estimator();
  REQUIRE(other->estimator_ == TallyEstimator::TRACKLENGTH);
}

namespace {

// Redirects std::cerr, to which warning() writes, while the object exists
class CerrCapture {
public:
  CerrCapture() : saved_ {std::cerr.rdbuf(buffer_.rdbuf())} {}
  ~CerrCapture() { std::cerr.rdbuf(saved_); }

  // The captured text, with each run of white space (including the line
  // breaks and indentation added by warning()) replaced by one space
  std::string text() const
  {
    std::istringstream stream {buffer_.str()};
    std::string word;
    std::string result;
    while (stream >> word)
      result += (result.empty() ? "" : " ") + word;
    return result;
  }

private:
  std::ostringstream buffer_;
  std::streambuf* saved_;
};

// Check the estimator of a tally as simulation initialization does, and
// return the warnings written
std::string check_estimator(Tally* tally)
{
  CerrCapture capture;
  tally->check_estimator();
  return capture.text();
}

// Number of occurrences of a string in a text
int count(const std::string& text, const std::string& sub)
{
  int n = 0;
  for (auto pos = text.find(sub); pos != std::string::npos;
       pos = text.find(sub, pos + sub.size()))
    ++n;
  return n;
}

// One warning that names the tally and the estimator that it now uses
void check_warning(const std::string& text, const Tally& tally)
{
  bool analog = tally.estimator_ == TallyEstimator::ANALOG;
  CHECK(count(text, "WARNING:") == 1);
  CHECK(count(text, fmt::format("Tally {} has a lifetime moment filter",
                      tally.id())) == 1);
  CHECK(count(text, "An analog estimator") == (analog ? 1 : 0));
  CHECK(count(text, "A collision estimator") == (analog ? 0 : 1));
}

std::string filter_types(const vector<Filter*>& filters)
{
  std::string types;
  for (const auto* f : filters)
    types += " " + f->type_str();
  return types;
}

} // namespace

TEST_CASE("Run-time lifetime moment tallies get the estimator of tallies.xml")
{
  auto* lifetime = Filter::create("lifetimemoment");
  auto* energyout = Filter::create("energyout");
  auto* energy = Filter::create("energy");
  auto* legendre = dynamic_cast<LegendreFilter*>(Filter::create("legendre"));
  legendre->set_order(1);
  auto* production = Filter::create("particleproduction");
  auto* spatial = Filter::create("spatiallegendre");
  auto* harmonics_scatter = dynamic_cast<SphericalHarmonicsFilter*>(
    Filter::create("sphericalharmonics"));
  harmonics_scatter->set_order(1);
  harmonics_scatter->set_cosine("scatter");
  auto* harmonics_particle = dynamic_cast<SphericalHarmonicsFilter*>(
    Filter::create("sphericalharmonics"));
  harmonics_particle->set_order(1);
  harmonics_particle->set_cosine("particle");

  using TE = TallyEstimator;
  struct Case {
    vector<Filter*> filters;
    std::string score;
    TallyEstimator estimator;   // of the same tally read from tallies.xml
    TallyEstimator from_scores; // chosen by set_scores() after the filters
  };
  vector<Case> cases {
    // Another filter requires an analog estimator
    {{energyout, lifetime}, "nu-fission", TE::ANALOG, TE::ANALOG},
    {{lifetime, energyout}, "nu-fission", TE::ANALOG, TE::ANALOG},
    {{legendre, lifetime}, "scatter", TE::ANALOG, TE::ANALOG},
    {{legendre, lifetime}, "flux", TE::ANALOG, TE::TRACKLENGTH},
    {{lifetime, legendre}, "flux", TE::ANALOG, TE::TRACKLENGTH},
    {{lifetime, legendre, energy}, "flux", TE::ANALOG, TE::TRACKLENGTH},
    {{production, lifetime}, "events", TE::ANALOG, TE::TRACKLENGTH},
    {{lifetime, production}, "events", TE::ANALOG, TE::TRACKLENGTH},
    {{harmonics_scatter, lifetime}, "scatter", TE::ANALOG, TE::TRACKLENGTH},
    {{lifetime, harmonics_scatter}, "scatter", TE::ANALOG, TE::TRACKLENGTH},
    // No other filter requires an analog estimator
    {{harmonics_particle, lifetime}, "scatter", TE::COLLISION, TE::TRACKLENGTH},
    {{lifetime, harmonics_particle}, "scatter", TE::COLLISION, TE::TRACKLENGTH},
    {{spatial, lifetime}, "flux", TE::COLLISION, TE::TRACKLENGTH},
    {{lifetime, spatial}, "flux", TE::COLLISION, TE::TRACKLENGTH},
    {{energy, lifetime}, "flux", TE::COLLISION, TE::TRACKLENGTH},
    {{lifetime}, "flux", TE::COLLISION, TE::TRACKLENGTH},
  };

  int32_t id = 1000;
  for (auto& c : cases) {
    INFO("filters:" << filter_types(c.filters) << ", score: " << c.score);

    // The same tally read from tallies.xml
    {
      std::string ids;
      for (const auto* f : c.filters)
        ids += fmt::format(" {}", f->id());
      std::string xml = fmt::format(
        "<tally id=\"{}\"><filters>{}</filters><scores>{}</scores></tally>",
        ++id, ids, c.score);
      pugi::xml_document doc;
      REQUIRE(doc.load_string(xml.c_str()));
      Tally tally(doc.child("tally"));
      CHECK(tally.estimator_ == c.estimator);
    }

    // Filters set before the scores, so that set_scores() may already choose
    // an analog estimator
    Tally* filters_first = Tally::create(++id);
    filters_first->set_filters(c.filters);
    filters_first->set_scores({c.score});
    CHECK(filters_first->estimator_ == c.from_scores);
    auto text = check_estimator(filters_first);
    CHECK(filters_first->estimator_ == c.estimator);
    if (c.from_scores == TE::TRACKLENGTH) {
      check_warning(text, *filters_first);
    } else {
      CHECK(text.empty());
    }

    // Scores set before the filters, so that only check_estimator() sees the
    // filters
    Tally* scores_first = Tally::create(++id);
    scores_first->set_scores({c.score});
    scores_first->set_filters(c.filters);
    CHECK(scores_first->estimator_ == TE::TRACKLENGTH);
    text = check_estimator(scores_first);
    CHECK(scores_first->estimator_ == c.estimator);
    check_warning(text, *scores_first);

    // Checking again changes nothing
    CHECK(check_estimator(scores_first).empty());
    CHECK(scores_first->estimator_ == c.estimator);
  }
}

TEST_CASE("Run-time lifetime moment tallies keep estimators other than track "
          "length")
{
  auto* lifetime = Filter::create("lifetimemoment");
  auto* energyout = Filter::create("energyout");
  auto* legendre = dynamic_cast<LegendreFilter*>(Filter::create("legendre"));
  legendre->set_order(1);
  auto* harmonics = dynamic_cast<SphericalHarmonicsFilter*>(
    Filter::create("sphericalharmonics"));
  harmonics->set_order(1);
  harmonics->set_cosine("particle");

  // A tally with its estimator set through the C API, as by openmc.lib
  auto create = [](int32_t id, vector<Filter*> filters,
                  const std::string& score, const char* estimator) {
    Tally* tally = Tally::create(id);
    tally->set_scores({score});
    tally->set_filters(filters);
    REQUIRE(
      openmc_tally_set_estimator(model::tally_map.at(id), estimator) == 0);
    return tally;
  };

  // Only a track-length estimator is replaced: a collision estimator set at
  // run time is kept even beside a filter that requires an analog estimator
  Tally* collision =
    create(2001, {energyout, lifetime}, "nu-fission", "collision");
  CHECK(check_estimator(collision).empty());
  CHECK(collision->estimator_ == TallyEstimator::COLLISION);

  // An analog estimator is kept, even where a collision estimator would do
  Tally* analog = create(2002, {harmonics, lifetime}, "scatter", "analog");
  CHECK(check_estimator(analog).empty());
  CHECK(analog->estimator_ == TallyEstimator::ANALOG);

  // A track-length estimator set explicitly is replaced like the default one
  Tally* tracklength =
    create(2003, {legendre, lifetime}, "flux", "tracklength");
  auto text = check_estimator(tracklength);
  CHECK(tracklength->estimator_ == TallyEstimator::ANALOG);
  check_warning(text, *tracklength);
}

TEST_CASE("Run-time tallies without a lifetime moment filter keep their "
          "estimator")
{
  auto* energyout = Filter::create("energyout");
  auto* energy = Filter::create("energy");
  auto* legendre = dynamic_cast<LegendreFilter*>(Filter::create("legendre"));
  legendre->set_order(1);
  auto* production = Filter::create("particleproduction");
  auto* spatial = Filter::create("spatiallegendre");
  auto* harmonics = dynamic_cast<SphericalHarmonicsFilter*>(
    Filter::create("sphericalharmonics"));
  harmonics->set_order(1);
  harmonics->set_cosine("scatter");

  // check_estimator() only changes tallies with a lifetime moment filter;
  // other run-time tallies keep the estimator that set_scores() chose
  using TE = TallyEstimator;
  struct Case {
    vector<Filter*> filters;
    std::string score;
    TallyEstimator from_scores; // chosen by set_scores() after the filters
  };
  vector<Case> cases {
    {{energyout}, "nu-fission", TE::ANALOG},
    {{legendre}, "flux", TE::TRACKLENGTH},
    {{production}, "events", TE::TRACKLENGTH},
    {{harmonics}, "scatter", TE::TRACKLENGTH},
    {{spatial}, "flux", TE::TRACKLENGTH},
    {{energy}, "flux", TE::TRACKLENGTH},
  };

  int32_t id = 3000;
  for (auto& c : cases) {
    INFO("filters:" << filter_types(c.filters) << ", score: " << c.score);

    Tally* filters_first = Tally::create(++id);
    filters_first->set_filters(c.filters);
    filters_first->set_scores({c.score});
    CHECK(filters_first->estimator_ == c.from_scores);
    CHECK(check_estimator(filters_first).empty());
    CHECK(filters_first->estimator_ == c.from_scores);

    Tally* scores_first = Tally::create(++id);
    scores_first->set_scores({c.score});
    scores_first->set_filters(c.filters);
    CHECK(scores_first->estimator_ == TE::TRACKLENGTH);
    CHECK(check_estimator(scores_first).empty());
    CHECK(scores_first->estimator_ == TE::TRACKLENGTH);
  }
}

namespace {

// Saves the settings that the estimator of a tally depends on, and those that
// reading a tally with an IFP score from XML changes, and restores them
class SettingsGuard {
public:
  SettingsGuard()
    : run_CE_ {settings::run_CE},
      photon_transport_ {settings::photon_transport},
      run_mode_ {settings::run_mode}, n_inactive_ {settings::n_inactive},
      ifp_n_generation_ {settings::ifp_n_generation},
      ifp_lifetime_on_ {settings::ifp_lifetime_on},
      ifp_delayed_group_on_ {settings::ifp_delayed_group_on}
  {}
  ~SettingsGuard()
  {
    settings::run_CE = run_CE_;
    settings::photon_transport = photon_transport_;
    settings::run_mode = run_mode_;
    settings::n_inactive = n_inactive_;
    settings::ifp_n_generation = ifp_n_generation_;
    settings::ifp_lifetime_on = ifp_lifetime_on_;
    settings::ifp_delayed_group_on = ifp_delayed_group_on_;
  }

private:
  bool run_CE_;
  bool photon_transport_;
  RunMode run_mode_;
  int32_t n_inactive_;
  int ifp_n_generation_;
  bool ifp_lifetime_on_;
  bool ifp_delayed_group_on_;
};

ParticleFilter* particle_filter(vector<ParticleType> particles)
{
  auto* filter = dynamic_cast<ParticleFilter*>(Filter::create("particle"));
  filter->set_particles(particles);
  return filter;
}

std::string join(const vector<std::string>& words)
{
  std::string text;
  for (const auto& word : words)
    text += (text.empty() ? "" : " ") + word;
  return text;
}

} // namespace

TEST_CASE("Run-time lifetime moment tallies follow the estimator rules of "
          "tallies.xml")
{
  auto* lifetime = Filter::create("lifetimemoment");
  auto* energyout = Filter::create("energyout");
  auto* legendre = dynamic_cast<LegendreFilter*>(Filter::create("legendre"));
  legendre->set_order(1);
  auto* production = Filter::create("particleproduction");
  auto* reaction = Filter::create("reaction");
  auto* spatial = Filter::create("spatiallegendre");
  auto* zernike = Filter::create("zernike");
  auto* zernike_radial = Filter::create("zernikeradial");
  auto* harmonics = dynamic_cast<SphericalHarmonicsFilter*>(
    Filter::create("sphericalharmonics"));
  harmonics->set_order(1);
  harmonics->set_cosine("scatter");
  auto* neutron = particle_filter({ParticleType::neutron()});
  auto* photon = particle_filter({ParticleType::photon()});
  auto* neutron_photon =
    particle_filter({ParticleType::neutron(), ParticleType::photon()});

  // Tallies with an IFP score are read from XML as in an eigenvalue run
  SettingsGuard guard;
  settings::run_mode = RunMode::EIGENVALUE;
  settings::n_inactive = 5;
  settings::ifp_n_generation = 2;

  // A tally read from tallies.xml gets its estimator from its filters, in
  // their order, and then from its scores, in their order; a later rule
  // replaces the choice of an earlier one. The warning names the filter or
  // score that chose the estimator in use: the first of the rules that choose
  // it after the last rule that chooses the other one, if any rule does.
  enum class Mode { CE, MG, PHOTON };
  auto mode_name = [](Mode mode) {
    switch (mode) {
    case Mode::MG:
      return "multigroup";
    case Mode::PHOTON:
      return "continuous energy with photon transport";
    default:
      return "continuous energy";
    }
  };
  using TE = TallyEstimator;
  struct Case {
    Mode mode;
    vector<Filter*> filters;
    vector<std::string> scores;
    TallyEstimator estimator;   // of the same tally read from tallies.xml
    TallyEstimator from_scores; // chosen by set_scores() after the filters
    std::string selected_by;    // named by the warning, if anything is
  };
  vector<Case> cases {
    // A later filter replaces the choice of an earlier one
    {Mode::CE, {legendre, spatial, lifetime}, {"flux"}, TE::COLLISION,
      TE::TRACKLENGTH, "spatiallegendre filter"},
    {Mode::CE, {spatial, legendre, lifetime}, {"flux"}, TE::ANALOG,
      TE::TRACKLENGTH, "legendre filter"},
    {Mode::CE, {legendre, zernike, lifetime}, {"flux"}, TE::COLLISION,
      TE::TRACKLENGTH, "zernike filter"},
    {Mode::CE, {legendre, zernike_radial, lifetime}, {"flux"}, TE::COLLISION,
      TE::TRACKLENGTH, "zernikeradial filter"},
    {Mode::CE, {lifetime, zernike, legendre}, {"flux"}, TE::ANALOG,
      TE::TRACKLENGTH, "legendre filter"},
    {Mode::CE, {energyout, spatial, lifetime}, {"events"}, TE::COLLISION,
      TE::TRACKLENGTH, "spatiallegendre filter"},
    {Mode::CE, {harmonics, spatial, lifetime}, {"scatter"}, TE::COLLISION,
      TE::TRACKLENGTH, "spatiallegendre filter"},
    {Mode::CE, {production, zernike, lifetime}, {"events"}, TE::COLLISION,
      TE::TRACKLENGTH, "zernike filter"},
    {Mode::CE, {energyout, lifetime}, {"events"}, TE::ANALOG, TE::TRACKLENGTH,
      "energyout filter"},
    // The lifetime moment and reaction filters only replace a track-length
    // estimator, and the warning does not name them
    {Mode::CE, {lifetime, spatial}, {"flux"}, TE::COLLISION, TE::TRACKLENGTH,
      "spatiallegendre filter"},
    {Mode::CE, {lifetime}, {"flux"}, TE::COLLISION, TE::TRACKLENGTH, ""},
    {Mode::CE, {reaction, lifetime}, {"flux"}, TE::COLLISION, TE::TRACKLENGTH,
      ""},
    // Scatter and the nu-fission scores with an outgoing energy filter, and
    // scatter with a Legendre filter, choose an analog estimator
    {Mode::CE, {legendre, spatial, lifetime}, {"scatter"}, TE::ANALOG,
      TE::ANALOG, "scatter score"},
    {Mode::CE, {energyout, spatial, lifetime}, {"scatter"}, TE::ANALOG,
      TE::ANALOG, "scatter score"},
    {Mode::CE, {spatial, lifetime}, {"scatter"}, TE::COLLISION, TE::TRACKLENGTH,
      "spatiallegendre filter"},
    {Mode::CE, {energyout, spatial, lifetime}, {"nu-fission"}, TE::ANALOG,
      TE::ANALOG, "nu-fission score"},
    {Mode::CE, {energyout, spatial, lifetime}, {"delayed-nu-fission"},
      TE::ANALOG, TE::ANALOG, "delayed-nu-fission score"},
    {Mode::CE, {energyout, spatial, lifetime}, {"prompt-nu-fission"},
      TE::ANALOG, TE::ANALOG, "prompt-nu-fission score"},
    {Mode::CE, {spatial, lifetime}, {"nu-fission"}, TE::COLLISION,
      TE::TRACKLENGTH, "spatiallegendre filter"},
    {Mode::CE, {legendre, spatial, lifetime}, {"nu-fission"}, TE::COLLISION,
      TE::TRACKLENGTH, "spatiallegendre filter"},
    {Mode::CE, {energyout, lifetime}, {"nu-fission"}, TE::ANALOG, TE::ANALOG,
      "energyout filter"},
    // nu-scatter chooses an analog estimator in continuous-energy mode, and in
    // multigroup mode with an outgoing energy or Legendre filter
    {Mode::CE, {lifetime}, {"nu-scatter"}, TE::ANALOG, TE::ANALOG,
      "nu-scatter score"},
    {Mode::CE, {spatial, lifetime}, {"nu-scatter"}, TE::ANALOG, TE::ANALOG,
      "nu-scatter score"},
    {Mode::CE, {energyout, lifetime}, {"nu-scatter"}, TE::ANALOG, TE::ANALOG,
      "energyout filter"},
    {Mode::CE, {lifetime}, {"flux", "nu-scatter"}, TE::ANALOG, TE::ANALOG,
      "nu-scatter score"},
    {Mode::CE, {lifetime}, {"nu-scatter", "flux"}, TE::ANALOG, TE::ANALOG,
      "nu-scatter score"},
    {Mode::MG, {lifetime}, {"nu-scatter"}, TE::COLLISION, TE::TRACKLENGTH, ""},
    {Mode::MG, {spatial, lifetime}, {"nu-scatter"}, TE::COLLISION,
      TE::TRACKLENGTH, "spatiallegendre filter"},
    {Mode::MG, {legendre, spatial, lifetime}, {"nu-scatter"}, TE::ANALOG,
      TE::ANALOG, "nu-scatter score"},
    {Mode::MG, {energyout, spatial, lifetime}, {"nu-scatter"}, TE::ANALOG,
      TE::ANALOG, "nu-scatter score"},
    // The IFP scores choose a collision estimator
    {Mode::CE, {energyout, lifetime}, {"ifp-time-numerator"}, TE::COLLISION,
      TE::COLLISION, "ifp-time-numerator score"},
    {Mode::CE, {energyout, lifetime}, {"ifp-beta-numerator"}, TE::COLLISION,
      TE::COLLISION, "ifp-beta-numerator score"},
    {Mode::CE, {energyout, lifetime}, {"ifp-denominator"}, TE::COLLISION,
      TE::COLLISION, "ifp-denominator score"},
    {Mode::CE, {energyout, lifetime},
      {"ifp-time-numerator", "ifp-beta-numerator", "ifp-denominator"},
      TE::COLLISION, TE::COLLISION, "ifp-time-numerator score"},
    {Mode::CE, {lifetime}, {"ifp-denominator"}, TE::COLLISION, TE::COLLISION,
      "ifp-denominator score"},
    // Of two scores that choose different estimators, the later one decides
    {Mode::CE, {lifetime}, {"nu-scatter", "ifp-denominator"}, TE::COLLISION,
      TE::COLLISION, "ifp-denominator score"},
    {Mode::CE, {lifetime}, {"ifp-denominator", "nu-scatter"}, TE::ANALOG,
      TE::ANALOG, "nu-scatter score"},
    // With photon transport, heating chooses a collision estimator unless a
    // particle filter restricts the tally to neutrons
    {Mode::PHOTON, {energyout, lifetime}, {"heating"}, TE::COLLISION,
      TE::COLLISION, "heating score"},
    {Mode::PHOTON, {energyout, neutron, lifetime}, {"heating"}, TE::ANALOG,
      TE::TRACKLENGTH, "energyout filter"},
    {Mode::PHOTON, {energyout, neutron_photon, lifetime}, {"heating"},
      TE::COLLISION, TE::COLLISION, "heating score"},
    {Mode::PHOTON, {energyout, photon, lifetime}, {"heating"}, TE::COLLISION,
      TE::COLLISION, "heating score"},
    {Mode::PHOTON, {energyout, neutron, photon, lifetime}, {"heating"},
      TE::ANALOG, TE::TRACKLENGTH, "energyout filter"},
    {Mode::PHOTON, {energyout, photon, neutron, lifetime}, {"heating"},
      TE::ANALOG, TE::TRACKLENGTH, "energyout filter"},
    {Mode::PHOTON, {lifetime}, {"heating"}, TE::COLLISION, TE::COLLISION,
      "heating score"},
    {Mode::PHOTON, {neutron, lifetime}, {"heating"}, TE::COLLISION,
      TE::TRACKLENGTH, ""},
    {Mode::CE, {energyout, lifetime}, {"heating"}, TE::ANALOG, TE::TRACKLENGTH,
      "energyout filter"},
  };

  int32_t id = 5000;
  for (size_t i = 0; i < cases.size(); ++i) {
    auto& c = cases[i];
    settings::run_CE = c.mode != Mode::MG;
    settings::photon_transport = c.mode == Mode::PHOTON;
    auto scores = join(c.scores);
    INFO("case " << i + 1 << ": " << mode_name(c.mode) << ", filters:"
                 << filter_types(c.filters) << ", scores: " << scores);

    // The same tally read from tallies.xml
    {
      std::string ids;
      for (const auto* f : c.filters)
        ids += fmt::format(" {}", f->id());
      std::string xml = fmt::format(
        "<tally id=\"{}\"><filters>{}</filters><scores>{}</scores></tally>",
        ++id, ids, scores);
      pugi::xml_document doc;
      REQUIRE(doc.load_string(xml.c_str()));
      Tally tally(doc.child("tally"));
      CHECK(tally.estimator_ == c.estimator);
    }

    // A track-length estimator is replaced by that estimator, with one warning
    // that names it and what chose it
    auto check_replaced = [&c](Tally* tally) {
      auto text = check_estimator(tally);
      CHECK(tally->estimator_ == c.estimator);
      CHECK(count(text, "WARNING:") == 1);
      auto message = fmt::format(
        "Tally {} has a lifetime moment filter, which cannot be used with a "
        "track-length estimator. {}{} is used instead.",
        tally->id(),
        c.estimator == TE::ANALOG ? "An analog estimator"
                                  : "A collision estimator",
        c.selected_by.empty()
          ? ""
          : fmt::format(", which its {} selects,", c.selected_by));
      CHECK(count(text, message) == 1);
    };
    auto set_tracklength = [](Tally* tally) {
      REQUIRE(openmc_tally_set_estimator(
                model::tally_map.at(tally->id()), "tracklength") == 0);
    };

    // A track-length estimator set explicitly after the filters and scores,
    // whatever set_scores() chose
    {
      INFO("filters, scores, track-length estimator");
      Tally* tally = Tally::create(++id);
      tally->set_filters(c.filters);
      tally->set_scores(c.scores);
      CHECK(tally->estimator_ == c.from_scores);
      set_tracklength(tally);
      check_replaced(tally);

      // Checking again changes nothing
      CHECK(check_estimator(tally).empty());
      CHECK(tally->estimator_ == c.estimator);
    }

    // The scores set before the filters, so that set_scores() did not see them
    {
      INFO("scores, filters, track-length estimator");
      Tally* tally = Tally::create(++id);
      tally->set_scores(c.scores);
      tally->set_filters(c.filters);
      set_tracklength(tally);
      check_replaced(tally);
    }

    // The estimator that set_scores() chose after the filters is only
    // replaced if it is a track-length one
    {
      INFO("filters, scores");
      Tally* tally = Tally::create(++id);
      tally->set_filters(c.filters);
      tally->set_scores(c.scores);
      if (c.from_scores == TE::TRACKLENGTH) {
        check_replaced(tally);
      } else {
        CHECK(check_estimator(tally).empty());
        CHECK(tally->estimator_ == c.estimator);
      }
    }
  }
}

TEST_CASE("Delayed group born filter bins by the birth delayed group")
{
  auto* filter =
    dynamic_cast<DelayedGroupBornFilter*>(Filter::create("delayedgroupborn"));
  REQUIRE(filter);
  REQUIRE(filter->type_str() == "delayedgroupborn");
  REQUIRE(filter->type() == FilterType::DELAYED_GROUP_BORN);

  // A filter without groups matches nothing
  Particle p;
  FilterMatch empty;
  filter->get_all_bins(p, TallyEstimator::TRACKLENGTH, empty);
  REQUIRE(empty.bins_.empty());

  vector<int> groups {0, 2, 3};
  filter->set_groups(groups);
  REQUIRE(filter->n_bins() == 3);
  REQUIRE(filter->text_label(0) == "Born Prompt");
  REQUIRE(filter->text_label(2) == "Born from Delayed Group 3");

  // Groups outside [0, MAX_DELAYED_GROUPS] and repeated groups are rejected,
  // and the filter is left unchanged
  vector<int> negative {0, -1};
  vector<int> too_large {MAX_DELAYED_GROUPS + 1};
  vector<int> repeated {1, 2, 1};
  REQUIRE_THROWS_AS(filter->set_groups(negative), std::invalid_argument);
  REQUIRE_THROWS_AS(filter->set_groups(too_large), std::invalid_argument);
  REQUIRE_THROWS_AS(filter->set_groups(repeated), std::invalid_argument);
  REQUIRE(filter->groups() == groups);
  REQUIRE(filter->n_bins() == 3);

  // The bin is given by the delayed group of the particle
  for (int bin = 0; bin < 3; ++bin) {
    p.delayed_group() = groups[bin];
    FilterMatch match;
    filter->get_all_bins(p, TallyEstimator::TRACKLENGTH, match);
    REQUIRE(match.bins_ == vector<int> {bin});
    REQUIRE(match.weights_ == vector<double> {1.0});
  }

  // A delayed group without a bin, or outside [0, MAX_DELAYED_GROUPS], is not
  // matched
  for (int g : {1, -1, MAX_DELAYED_GROUPS + 1}) {
    p.delayed_group() = g;
    FilterMatch no_match;
    filter->get_all_bins(p, TallyEstimator::ANALOG, no_match);
    REQUIRE(no_match.bins_.empty());
  }

  // The largest delayed group has a bin too. New groups replace the old ones,
  // and the weight of the particle is left to the scoring.
  vector<int> ends {MAX_DELAYED_GROUPS, 0};
  filter->set_groups(ends);
  REQUIRE(filter->n_bins() == 2);
  REQUIRE(filter->text_label(0) ==
          "Born from Delayed Group " + std::to_string(MAX_DELAYED_GROUPS));
  REQUIRE(filter->text_label(1) == "Born Prompt");
  p.wgt() = 0.5;
  for (int bin = 0; bin < 2; ++bin) {
    p.delayed_group() = ends[bin];
    FilterMatch match;
    filter->get_all_bins(p, TallyEstimator::COLLISION, match);
    REQUIRE(match.bins_ == vector<int> {bin});
    REQUIRE(match.weights_ == vector<double> {1.0});
  }
  p.delayed_group() = 2;
  FilterMatch old_group;
  filter->get_all_bins(p, TallyEstimator::COLLISION, old_group);
  REQUIRE(old_group.bins_.empty());

  // A tally does not treat the filter as a delayed group filter, so the score
  // restrictions of DelayedGroupFilter do not apply
  Tally* tally = Tally::create();
  tally->add_filter(filter);
  REQUIRE(tally->delayedgroup_filter_ == C_NONE);
  tally->set_scores({"nu-fission", "absorption"});
  REQUIRE(tally->scores_.size() == 2);
}

namespace {

// Marks the simulation as initialized, as openmc_simulation_init() does, while
// the object exists
class SimulationInitialized {
public:
  SimulationInitialized() : saved_ {simulation::initialized}
  {
    simulation::initialized = true;
  }
  ~SimulationInitialized() { simulation::initialized = saved_; }

private:
  bool saved_;
};

EnergyFilter* three_group_filter()
{
  auto* filter = dynamic_cast<EnergyFilter*>(Filter::create("energy"));
  vector<double> edges {0.0, 1.0, 1.0e3, 20.0e6};
  filter->set_bins(edges);
  return filter;
}

std::string err_msg()
{
  return openmc_get_err_msg();
}

} // namespace

TEST_CASE("Lifetime moment order is fixed while a simulation is initialized")
{
  REQUIRE_FALSE(simulation::initialized);
  const std::string refused = "The order of a lifetime moment filter cannot "
                              "be changed while a simulation is initialized.";

  // A filter of order 2 read from XML, used by a tally after an energy filter
  pugi::xml_document doc;
  REQUIRE(doc.load_string(
    "<filter id=\"9101\" type=\"lifetimemoment\"><order>2</order></filter>"));
  auto* xml_filter =
    dynamic_cast<LifetimeMomentFilter*>(Filter::create(doc.child("filter")));
  REQUIRE(xml_filter);
  REQUIRE(xml_filter->order() == 2);
  auto* energy = three_group_filter();
  vector<Filter*> filters {energy, xml_filter};
  Tally* tally = Tally::create();
  tally->set_filters(filters);
  tally->set_scores({"flux"});
  tally->set_strides();
  tally->init_results();
  REQUIRE(tally->n_filter_bins() == 9);
  REQUIRE(tally->results().shape() == vector<size_t> {9, 1, 3});

  // A filter created through the C API and used by no tally
  int32_t i_api = -1;
  REQUIRE(openmc_new_filter("lifetimemoment", &i_api) == 0);
  REQUIRE(openmc_lifetime_moment_filter_set_order(i_api, 1) == 0);
  auto* api_filter =
    dynamic_cast<LifetimeMomentFilter*>(model::tally_filters[i_api].get());
  REQUIRE(api_filter);
  REQUIRE(api_filter->n_bins() == 2);

  int32_t i_xml = model::filter_map.at(xml_filter->id());
  int32_t i_energy = model::filter_map.at(energy->id());
  int32_t past_end = model::tally_filters.size();

  // Input errors keep their codes in both states
  auto check_input_errors = [&]() {
    set_errmsg("");
    REQUIRE(openmc_lifetime_moment_filter_set_order(i_xml, -1) ==
            OPENMC_E_INVALID_ARGUMENT);
    REQUIRE(err_msg() == "Lifetime moment order must be non-negative.");
    for (int order : {0, 2, 3}) {
      set_errmsg("");
      REQUIRE(openmc_lifetime_moment_filter_set_order(i_energy, order) ==
              OPENMC_E_INVALID_TYPE);
      REQUIRE(err_msg() == "Not a lifetime moment filter.");
    }
    REQUIRE(openmc_lifetime_moment_filter_set_order(past_end, 3) ==
            OPENMC_E_OUT_OF_BOUNDS);
    REQUIRE(
      openmc_lifetime_moment_filter_set_order(-1, 3) == OPENMC_E_OUT_OF_BOUNDS);
  };

  {
    SimulationInitialized initialized;

    // A change is refused with OPENMC_E_ALLOCATE and the message set, and the
    // filter and the tally are unchanged
    set_errmsg("");
    REQUIRE(
      openmc_lifetime_moment_filter_set_order(i_xml, 3) == OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == refused);
    REQUIRE(xml_filter->order() == 2);
    REQUIRE(xml_filter->n_bins() == 3);
    set_errmsg("");
    REQUIRE(
      openmc_lifetime_moment_filter_set_order(i_api, 0) == OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == refused);
    REQUIRE(api_filter->order() == 1);
    REQUIRE(api_filter->n_bins() == 2);
    REQUIRE(
      openmc_lifetime_moment_filter_set_order(i_api, 4) == OPENMC_E_ALLOCATE);
    int order = -1;
    REQUIRE(openmc_lifetime_moment_filter_get_order(i_api, &order) == 0);
    REQUIRE(order == 1);
    tally->set_strides();
    REQUIRE(tally->n_filter_bins() == 9);
    REQUIRE(tally->results().shape() == vector<size_t> {9, 1, 3});

    // Setting the current order is not a change
    REQUIRE(openmc_lifetime_moment_filter_set_order(i_xml, 2) == 0);
    REQUIRE(openmc_lifetime_moment_filter_set_order(i_api, 1) == 0);
    REQUIRE(xml_filter->order() == 2);
    REQUIRE(api_filter->order() == 1);

    check_input_errors();
    REQUIRE(xml_filter->order() == 2);
    REQUIRE(xml_filter->n_bins() == 3);
  }

  // Before the simulation is initialized, or after it is finalized, the order
  // may change, and the next initialization sizes the tally from it
  REQUIRE_FALSE(simulation::initialized);
  check_input_errors();
  REQUIRE(openmc_lifetime_moment_filter_set_order(i_xml, 3) == 0);
  REQUIRE(xml_filter->order() == 3);
  REQUIRE(xml_filter->n_bins() == 4);
  REQUIRE(openmc_lifetime_moment_filter_set_order(i_api, 0) == 0);
  REQUIRE(api_filter->order() == 0);
  REQUIRE(api_filter->n_bins() == 1);
  tally->set_strides();
  tally->init_results();
  REQUIRE(tally->n_filter_bins() == 12);
  REQUIRE(tally->results().shape() == vector<size_t> {12, 1, 3});
}

TEST_CASE("The estimator of a lifetime moment tally is fixed while a "
          "simulation is initialized")
{
  REQUIRE_FALSE(simulation::initialized);
  using TE = TallyEstimator;
  const std::string refused =
    "The estimator of a volume tally with a lifetime moment filter cannot be "
    "changed while a simulation is initialized.";
  auto* lifetime = Filter::create("lifetimemoment");
  auto* energy = three_group_filter();

  // A volume tally whose track-length estimator is replaced by a collision
  // estimator when the simulation is initialized
  vector<Filter*> energy_lifetime {energy, lifetime};
  Tally* pointwise = Tally::create();
  pointwise->set_filters(energy_lifetime);
  pointwise->set_scores({"flux"});
  REQUIRE(pointwise->estimator_ == TE::TRACKLENGTH);
  check_estimator(pointwise);
  REQUIRE(pointwise->estimator_ == TE::COLLISION);

  // An analog tally, with the lifetime moment filter first
  vector<Filter*> lifetime_energy {lifetime, energy};
  Tally* analog = Tally::create();
  analog->set_filters(lifetime_energy);
  analog->set_scores({"flux"});

  // A tally without a lifetime moment filter
  vector<Filter*> energy_only {energy};
  Tally* other = Tally::create();
  other->set_filters(energy_only);
  other->set_scores({"flux"});
  REQUIRE(other->estimator_ == TE::TRACKLENGTH);

  int32_t i_pointwise = model::tally_map.at(pointwise->id());
  int32_t i_analog = model::tally_map.at(analog->id());
  int32_t i_other = model::tally_map.at(other->id());
  REQUIRE(openmc_tally_set_estimator(i_analog, "analog") == 0);
  REQUIRE(analog->estimator_ == TE::ANALOG);
  int32_t past_end = model::tallies.size();

  // Input errors keep their codes in both states
  auto check_input_errors = [&]() {
    for (int32_t i : {i_pointwise, i_analog, i_other}) {
      set_errmsg("");
      REQUIRE(openmc_tally_set_estimator(i, "pointwise") ==
              OPENMC_E_INVALID_ARGUMENT);
      REQUIRE(err_msg() == "Unknown tally estimator: pointwise");
    }
    for (int32_t i : {past_end, -1}) {
      set_errmsg("");
      REQUIRE(
        openmc_tally_set_estimator(i, "collision") == OPENMC_E_OUT_OF_BOUNDS);
      REQUIRE(err_msg() == "Index in tallies array is out of bounds.");
    }
  };

  {
    SimulationInitialized initialized;

    // Every change of the estimator of a tally with a lifetime moment filter
    // is refused with OPENMC_E_ALLOCATE and the message set, and the estimator
    // is unchanged
    for (const char* estimator : {"tracklength", "analog"}) {
      INFO("collision to " << estimator);
      set_errmsg("");
      REQUIRE(openmc_tally_set_estimator(i_pointwise, estimator) ==
              OPENMC_E_ALLOCATE);
      REQUIRE(err_msg() == refused);
      REQUIRE(pointwise->estimator_ == TE::COLLISION);
    }
    for (const char* estimator : {"collision", "tracklength"}) {
      INFO("analog to " << estimator);
      set_errmsg("");
      REQUIRE(
        openmc_tally_set_estimator(i_analog, estimator) == OPENMC_E_ALLOCATE);
      REQUIRE(err_msg() == refused);
      REQUIRE(analog->estimator_ == TE::ANALOG);
    }
    int value = -1;
    REQUIRE(openmc_tally_get_estimator(i_pointwise, &value) == 0);
    REQUIRE(value == static_cast<int>(TE::COLLISION));

    // Setting the current estimator is not a change
    REQUIRE(openmc_tally_set_estimator(i_pointwise, "collision") == 0);
    REQUIRE(openmc_tally_set_estimator(i_analog, "analog") == 0);
    REQUIRE(pointwise->estimator_ == TE::COLLISION);
    REQUIRE(analog->estimator_ == TE::ANALOG);

    // Other tallies change their estimator as before
    REQUIRE(openmc_tally_set_estimator(i_other, "collision") == 0);
    REQUIRE(other->estimator_ == TE::COLLISION);
    REQUIRE(openmc_tally_set_estimator(i_other, "analog") == 0);
    REQUIRE(other->estimator_ == TE::ANALOG);
    REQUIRE(openmc_tally_set_estimator(i_other, "tracklength") == 0);
    REQUIRE(other->estimator_ == TE::TRACKLENGTH);

    check_input_errors();
    REQUIRE(pointwise->estimator_ == TE::COLLISION);
    REQUIRE(analog->estimator_ == TE::ANALOG);
  }

  // Before the simulation is initialized, or after it is finalized, every
  // estimator may be set, and the next initialization replaces a track-length
  // estimator again
  REQUIRE_FALSE(simulation::initialized);
  check_input_errors();
  REQUIRE(openmc_tally_set_estimator(i_pointwise, "analog") == 0);
  REQUIRE(pointwise->estimator_ == TE::ANALOG);
  REQUIRE(openmc_tally_set_estimator(i_analog, "collision") == 0);
  REQUIRE(analog->estimator_ == TE::COLLISION);
  REQUIRE(openmc_tally_set_estimator(i_pointwise, "tracklength") == 0);
  REQUIRE(pointwise->estimator_ == TE::TRACKLENGTH);
  check_estimator(pointwise);
  REQUIRE(pointwise->estimator_ == TE::COLLISION);
}

TEST_CASE("Surface lifetime moment tallies may change their estimator while a "
          "simulation is initialized")
{
  REQUIRE_FALSE(simulation::initialized);
  using TE = TallyEstimator;
  auto* lifetime = Filter::create("lifetimemoment");

  // The estimator refusal applies only to volume tallies, the only ones
  // Tally::check_estimator constrains, so surface and mesh surface current
  // tallies with a lifetime moment filter may change estimator while the
  // simulation is initialized
  vector<Filter*> surface_filters {Filter::create("surface"), lifetime};
  Tally* surface = Tally::create();
  surface->set_filters(surface_filters);
  surface->set_scores({"current"});
  REQUIRE(surface->type_ == TallyType::SURFACE);
  REQUIRE(surface->estimator_ == TE::ANALOG);
  vector<Filter*> mesh_filters {Filter::create("meshsurface"), lifetime};
  Tally* mesh_surface = Tally::create();
  mesh_surface->set_filters(mesh_filters);
  mesh_surface->set_scores({"current"});
  REQUIRE(mesh_surface->type_ == TallyType::MESH_SURFACE);
  REQUIRE(mesh_surface->estimator_ == TE::TRACKLENGTH);

  const std::pair<const char*, TE> estimators[] {{"collision", TE::COLLISION},
    {"tracklength", TE::TRACKLENGTH}, {"analog", TE::ANALOG}};
  SimulationInitialized initialized;
  for (Tally* tally : {surface, mesh_surface}) {
    INFO("tally type " << static_cast<int>(tally->type_));
    int32_t index = model::tally_map.at(tally->id());
    for (const auto& [name, estimator] : estimators) {
      INFO("estimator " << name);
      REQUIRE(openmc_tally_set_estimator(index, name) == 0);
      REQUIRE(tally->estimator_ == estimator);
    }
  }
}

TEST_CASE("A lifetime moment tally with a track-length estimator cannot become "
          "a volume tally while a simulation is initialized")
{
  REQUIRE_FALSE(simulation::initialized);
  using TE = TallyEstimator;
  using TT = TallyType;
  const std::string refused =
    "A tally with a lifetime moment filter and a track-length estimator "
    "cannot be changed to a volume tally while a simulation is initialized.";
  auto* lifetime = Filter::create("lifetimemoment");
  auto* energy = three_group_filter();

  // A volume tally whose track-length estimator is replaced by a collision
  // estimator when the simulation is initialized
  vector<Filter*> energy_lifetime {energy, lifetime};
  Tally* volume = Tally::create();
  volume->set_filters(energy_lifetime);
  volume->set_scores({"flux"});
  check_estimator(volume);
  REQUIRE(volume->type_ == TT::VOLUME);
  REQUIRE(volume->estimator_ == TE::COLLISION);

  // Mesh surface current tallies with a lifetime moment filter, with a
  // track-length, a collision and an analog estimator
  vector<Filter*> mesh_lifetime {Filter::create("meshsurface"), lifetime};
  Tally* track = Tally::create();
  track->set_filters(mesh_lifetime);
  track->set_scores({"current"});
  REQUIRE(track->type_ == TT::MESH_SURFACE);
  REQUIRE(track->estimator_ == TE::TRACKLENGTH);
  Tally* collision = Tally::create();
  collision->set_filters(mesh_lifetime);
  collision->set_scores({"current"});
  collision->estimator_ = TE::COLLISION;
  Tally* analog = Tally::create();
  analog->set_filters(mesh_lifetime);
  analog->set_scores({"current"});
  analog->estimator_ = TE::ANALOG;

  // A surface tally with a track-length estimator and no lifetime moment
  // filter
  vector<Filter*> surface_only {Filter::create("surface")};
  Tally* other = Tally::create();
  other->set_filters(surface_only);
  other->set_scores({"current"});
  other->estimator_ = TE::TRACKLENGTH;
  REQUIRE(other->type_ == TT::SURFACE);

  // A volume tally with a lifetime moment filter that kept a track-length
  // estimator, as a tally does until the simulation is initialized
  Tally* unchecked = Tally::create();
  unchecked->set_filters(energy_lifetime);
  unchecked->set_scores({"flux"});
  REQUIRE(unchecked->type_ == TT::VOLUME);
  REQUIRE(unchecked->estimator_ == TE::TRACKLENGTH);

  int32_t i_volume = model::tally_map.at(volume->id());
  int32_t i_track = model::tally_map.at(track->id());
  int32_t i_collision = model::tally_map.at(collision->id());
  int32_t i_analog = model::tally_map.at(analog->id());
  int32_t i_other = model::tally_map.at(other->id());
  int32_t i_unchecked = model::tally_map.at(unchecked->id());
  int32_t past_end = model::tallies.size();

  auto require_state = [](const Tally* tally, TT type, TE estimator) {
    REQUIRE(tally->type_ == type);
    REQUIRE(tally->estimator_ == estimator);
    int value = -1;
    int32_t index = model::tally_map.at(tally->id());
    REQUIRE(openmc_tally_get_type(index, &value) == 0);
    REQUIRE(value == static_cast<int>(type));
    REQUIRE(openmc_tally_get_estimator(index, &value) == 0);
    REQUIRE(value == static_cast<int>(estimator));
  };

  // Input errors keep their codes and messages in both states, and leave the
  // tallies unchanged
  auto check_input_errors = [&]() {
    for (int32_t i : {i_volume, i_track, i_other}) {
      const auto* tally = model::tallies[i].get();
      TT type = tally->type_;
      TE estimator = tally->estimator_;
      set_errmsg("");
      REQUIRE(openmc_tally_set_type(i, "cell") == OPENMC_E_INVALID_ARGUMENT);
      REQUIRE(err_msg() == "Unknown tally type: cell");
      set_errmsg("");
      REQUIRE(openmc_tally_set_type(i, "Volume") == OPENMC_E_INVALID_ARGUMENT);
      REQUIRE(err_msg() == "Unknown tally type: Volume");
      require_state(tally, type, estimator);
    }
    for (int32_t i : {past_end, -1}) {
      for (const char* type : {"volume", "mesh-surface"}) {
        set_errmsg("");
        REQUIRE(openmc_tally_set_type(i, type) == OPENMC_E_OUT_OF_BOUNDS);
        REQUIRE(err_msg() == "Index in tallies array is out of bounds.");
      }
    }
  };

  check_input_errors();
  {
    SimulationInitialized initialized;
    check_input_errors();

    // The volume tally may become a mesh surface tally, which may then take a
    // track-length estimator, but it cannot become a volume tally again with
    // that estimator. The refusal leaves the type and the estimator unchanged.
    REQUIRE(openmc_tally_set_type(i_volume, "mesh-surface") == 0);
    REQUIRE(openmc_tally_set_estimator(i_volume, "tracklength") == 0);
    require_state(volume, TT::MESH_SURFACE, TE::TRACKLENGTH);
    set_errmsg("");
    REQUIRE(openmc_tally_set_type(i_volume, "volume") == OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == refused);
    require_state(volume, TT::MESH_SURFACE, TE::TRACKLENGTH);

    // From a surface tally as well; other changes of type are accepted
    REQUIRE(openmc_tally_set_type(i_volume, "surface") == 0);
    require_state(volume, TT::SURFACE, TE::TRACKLENGTH);
    set_errmsg("");
    REQUIRE(openmc_tally_set_type(i_volume, "volume") == OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == refused);
    require_state(volume, TT::SURFACE, TE::TRACKLENGTH);
    REQUIRE(openmc_tally_set_type(i_volume, "mesh-surface") == 0);
    require_state(volume, TT::MESH_SURFACE, TE::TRACKLENGTH);
    check_input_errors();

    // Once the estimator is no longer track length, the tally may become a
    // volume tally again
    REQUIRE(openmc_tally_set_estimator(i_volume, "collision") == 0);
    REQUIRE(openmc_tally_set_type(i_volume, "volume") == 0);
    require_state(volume, TT::VOLUME, TE::COLLISION);

    // The same for a mesh surface tally given a track-length estimator before
    // the simulation was initialized
    set_errmsg("");
    REQUIRE(openmc_tally_set_type(i_track, "volume") == OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == refused);
    require_state(track, TT::MESH_SURFACE, TE::TRACKLENGTH);

    // A tally with a lifetime moment filter and a collision or analog
    // estimator may become a volume tally
    REQUIRE(openmc_tally_set_type(i_collision, "volume") == 0);
    require_state(collision, TT::VOLUME, TE::COLLISION);
    REQUIRE(openmc_tally_set_type(i_analog, "volume") == 0);
    require_state(analog, TT::VOLUME, TE::ANALOG);

    // A tally with a track-length estimator and no lifetime moment filter may
    // become a volume tally
    REQUIRE(openmc_tally_set_type(i_other, "volume") == 0);
    require_state(other, TT::VOLUME, TE::TRACKLENGTH);

    // Setting the current type of a volume tally is not a change
    REQUIRE(openmc_tally_set_type(i_unchecked, "volume") == 0);
    require_state(unchecked, TT::VOLUME, TE::TRACKLENGTH);
    REQUIRE(openmc_tally_set_type(i_volume, "volume") == 0);
    require_state(volume, TT::VOLUME, TE::COLLISION);
    check_input_errors();
  }

  // Before the simulation is initialized, or after it is finalized, every
  // change of type is accepted, and the next initialization replaces a
  // track-length estimator of a volume tally again
  REQUIRE_FALSE(simulation::initialized);
  REQUIRE(openmc_tally_set_type(i_volume, "mesh-surface") == 0);
  REQUIRE(openmc_tally_set_estimator(i_volume, "tracklength") == 0);
  REQUIRE(openmc_tally_set_type(i_volume, "volume") == 0);
  require_state(volume, TT::VOLUME, TE::TRACKLENGTH);
  REQUIRE(openmc_tally_set_type(i_track, "volume") == 0);
  require_state(track, TT::VOLUME, TE::TRACKLENGTH);
  check_input_errors();
  check_estimator(volume);
  require_state(volume, TT::VOLUME, TE::COLLISION);
}

namespace {

// Removes the tallies and filters created after it when it goes out of scope,
// also when an assertion fails, so that the model is left as it was found
class CreatedTalliesAndFilters {
public:
  CreatedTalliesAndFilters()
    : n_tallies_ {model::tallies.size()},
      n_filters_ {model::tally_filters.size()}
  {}
  // The destructors of the tallies and filters remove their IDs from the maps
  ~CreatedTalliesAndFilters()
  {
    model::tallies.resize(n_tallies_);
    model::tally_filters.resize(n_filters_);
  }

private:
  size_t n_tallies_;
  size_t n_filters_;
};

// Sets the filters of a tally through the C API
int set_tally_filters(int32_t index, const vector<int32_t>& filters)
{
  return openmc_tally_set_filters(index, filters.size(), filters.data());
}

} // namespace

TEST_CASE("The filters of a lifetime moment tally are fixed while a "
          "simulation is initialized")
{
  REQUIRE_FALSE(simulation::initialized);
  CreatedTalliesAndFilters created;
  using TE = TallyEstimator;
  using TT = TallyType;
  using Indices = vector<int32_t>;
  const std::string refused =
    "The filters of a tally cannot be changed while a simulation is "
    "initialized when the tally has or would have a lifetime moment filter.";

  auto* lifetime =
    dynamic_cast<LifetimeMomentFilter*>(Filter::create("lifetimemoment"));
  REQUIRE(lifetime);
  lifetime->set_order(1);
  // A lifetime moment filter used by no tally
  auto* unused = Filter::create("lifetimemoment");
  auto* energy = three_group_filter();
  auto* coarse = dynamic_cast<EnergyFilter*>(Filter::create("energy"));
  vector<double> coarse_edges {0.0, 20.0e6};
  coarse->set_bins(coarse_edges);
  auto* mesh_surface = Filter::create("meshsurface");
  int32_t i_lifetime = model::filter_map.at(lifetime->id());
  int32_t i_unused = model::filter_map.at(unused->id());
  int32_t i_energy = model::filter_map.at(energy->id());
  int32_t i_coarse = model::filter_map.at(coarse->id());
  int32_t i_mesh = model::filter_map.at(mesh_surface->id());

  // A volume tally whose track-length estimator is replaced by a collision
  // estimator, and whose strides and results are sized, when the simulation
  // is initialized
  vector<Filter*> energy_lifetime {energy, lifetime};
  Tally* volume = Tally::create();
  volume->set_filters(energy_lifetime);
  volume->set_scores({"flux"});
  check_estimator(volume);
  volume->set_strides();
  volume->init_results();

  // A mesh surface current tally with a lifetime moment filter and a
  // track-length estimator, whose strides and results are sized
  vector<Filter*> mesh_lifetime {mesh_surface, lifetime};
  Tally* surface = Tally::create();
  surface->set_filters(mesh_lifetime);
  surface->set_scores({"current"});
  surface->set_strides();
  surface->init_results();

  // A volume tally with a track-length estimator and no lifetime moment
  // filter
  vector<Filter*> energy_only {energy};
  Tally* other = Tally::create();
  other->set_filters(energy_only);
  other->set_scores({"flux"});
  check_estimator(other);
  other->set_strides();
  other->init_results();

  int32_t i_volume = model::tally_map.at(volume->id());
  int32_t i_surface = model::tally_map.at(surface->id());
  int32_t i_other = model::tally_map.at(other->id());
  int32_t filter_past_end = model::tally_filters.size();
  int32_t tally_past_end = model::tallies.size();

  // The tallies with a lifetime moment filter as they were initialized
  auto require_unchanged = [&]() {
    REQUIRE(volume->filters() == Indices {i_energy, i_lifetime});
    REQUIRE(volume->type_ == TT::VOLUME);
    REQUIRE(volume->estimator_ == TE::COLLISION);
    REQUIRE(volume->n_filter_bins() == 6);
    REQUIRE(volume->strides(0) == 2);
    REQUIRE(volume->strides(1) == 1);
    REQUIRE(volume->results().shape() == vector<size_t> {6, 1, 3});
    REQUIRE(surface->filters() == Indices {i_mesh, i_lifetime});
    REQUIRE(surface->type_ == TT::MESH_SURFACE);
    REQUIRE(surface->estimator_ == TE::TRACKLENGTH);
    REQUIRE(surface->strides(0) == 2);
    REQUIRE(surface->strides(1) == 1);
  };
  require_unchanged();
  REQUIRE(other->filters() == Indices {i_energy});
  REQUIRE(other->estimator_ == TE::TRACKLENGTH);

  // A change refused with OPENMC_E_ALLOCATE and the message set
  auto require_refused = [&](int32_t index, const Indices& filters) {
    set_errmsg("");
    REQUIRE(set_tally_filters(index, filters) == OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == refused);
  };

  // Input errors keep their codes and messages in both states, and leave the
  // tallies unchanged
  auto check_input_errors = [&]() {
    Indices other_filters = other->filters();
    for (int32_t i : {i_volume, i_surface, i_other}) {
      for (const auto& filters :
        {Indices {filter_past_end}, Indices {i_energy, -1},
          Indices {i_energy, i_lifetime, filter_past_end}}) {
        set_errmsg("");
        REQUIRE(set_tally_filters(i, filters) == OPENMC_E_OUT_OF_BOUNDS);
        REQUIRE(err_msg() == "Index in tally filter array out of bounds.");
      }
    }
    for (int32_t i : {tally_past_end, -1}) {
      set_errmsg("");
      REQUIRE(set_tally_filters(i, {i_energy}) == OPENMC_E_OUT_OF_BOUNDS);
      REQUIRE(err_msg() == "Index in tallies array is out of bounds.");
    }
    require_unchanged();
    REQUIRE(other->filters() == other_filters);
  };

  check_input_errors();
  {
    SimulationInitialized initialized;
    check_input_errors();

    // Removing the lifetime moment filter, replacing it, adding another one,
    // changing the other filters or their order is refused and leaves the
    // tally unchanged
    for (const auto& filters :
      {Indices {i_energy}, Indices {}, Indices {i_lifetime},
        Indices {i_lifetime, i_energy},
        Indices {i_lifetime, i_energy, i_lifetime},
        Indices {i_energy, i_unused}, Indices {i_energy, i_lifetime, i_unused},
        Indices {i_coarse, i_lifetime},
        Indices {i_energy, i_coarse, i_lifetime}}) {
      INFO("volume tally, " << filters.size() << " filters");
      require_refused(i_volume, filters);
      require_unchanged();
    }

    // The same for a tally that is not a volume tally
    for (const auto& filters : {Indices {i_mesh}, Indices {i_lifetime, i_mesh},
           Indices {i_mesh, i_unused}}) {
      INFO("mesh surface tally, " << filters.size() << " filters");
      require_refused(i_surface, filters);
      require_unchanged();
    }

    // Adding a lifetime moment filter to a tally without one is refused and
    // leaves the tally unchanged
    for (const auto& filters :
      {Indices {i_energy, i_lifetime}, Indices {i_lifetime, i_energy},
        Indices {i_energy, i_unused}, Indices {i_lifetime}}) {
      INFO("tally without a lifetime moment filter, " << filters.size()
                                                      << " filters");
      require_refused(i_other, filters);
      REQUIRE(other->filters() == Indices {i_energy});
      REQUIRE(other->n_filter_bins() == 3);
      REQUIRE(other->strides(0) == 1);
      REQUIRE(other->estimator_ == TE::TRACKLENGTH);
    }

    // The current filters are accepted, also when a filter is repeated, and
    // the tally, its strides included, is left unchanged
    for (const auto& filters : {Indices {i_energy, i_lifetime},
           Indices {i_energy, i_lifetime, i_lifetime},
           Indices {i_energy, i_energy, i_lifetime},
           Indices {i_energy, i_lifetime, i_energy}}) {
      INFO("volume tally, " << filters.size() << " filters given");
      REQUIRE(set_tally_filters(i_volume, filters) == 0);
      require_unchanged();
    }
    REQUIRE(set_tally_filters(i_surface, {i_mesh, i_lifetime}) == 0);
    require_unchanged();

    // Removing the lifetime moment filter, changing the estimator and
    // attaching the filter again does not give a volume tally with a
    // track-length estimator
    require_refused(i_volume, {i_energy});
    set_errmsg("");
    REQUIRE(
      openmc_tally_set_estimator(i_volume, "tracklength") == OPENMC_E_ALLOCATE);
    REQUIRE(set_tally_filters(i_volume, {i_energy, i_lifetime}) == 0);
    require_unchanged();

    // Nor does removing it, changing the type and attaching it again
    require_refused(i_surface, {i_mesh});
    set_errmsg("");
    REQUIRE(openmc_tally_set_type(i_surface, "volume") == OPENMC_E_ALLOCATE);
    REQUIRE(set_tally_filters(i_surface, {i_mesh, i_lifetime}) == 0);
    require_unchanged();
    check_input_errors();

    // A tally without a lifetime moment filter may change its filters
    REQUIRE(set_tally_filters(i_other, {i_coarse}) == 0);
    REQUIRE(other->filters() == Indices {i_coarse});
    REQUIRE(set_tally_filters(i_other, {i_energy, i_coarse, i_energy}) == 0);
    REQUIRE(other->filters() == Indices {i_energy, i_coarse});
    REQUIRE(set_tally_filters(i_other, {}) == 0);
    REQUIRE(other->filters().empty());
    REQUIRE(set_tally_filters(i_other, {i_energy}) == 0);
    REQUIRE(other->filters() == Indices {i_energy});
    check_input_errors();
  }

  // Before the simulation is initialized, or after it is finalized, every
  // change of the filters is accepted, and the next initialization sizes the
  // tally from them
  REQUIRE_FALSE(simulation::initialized);
  check_input_errors();
  REQUIRE(set_tally_filters(i_volume, {i_energy}) == 0);
  REQUIRE(volume->filters() == Indices {i_energy});
  REQUIRE(set_tally_filters(i_volume, {i_lifetime, i_energy}) == 0);
  REQUIRE(volume->filters() == Indices {i_lifetime, i_energy});
  volume->set_strides();
  REQUIRE(volume->n_filter_bins() == 6);
  REQUIRE(volume->strides(0) == 3);
  REQUIRE(volume->strides(1) == 1);
  REQUIRE(set_tally_filters(i_surface, {i_mesh}) == 0);
  REQUIRE(surface->filters() == Indices {i_mesh});
  REQUIRE(set_tally_filters(i_other, {i_energy, i_unused}) == 0);
  REQUIRE(other->filters() == Indices {i_energy, i_unused});
}

TEST_CASE("A lifetime moment order whose number of bins overflows an int is "
          "refused")
{
  REQUIRE_FALSE(simulation::initialized);
  constexpr int int_max = std::numeric_limits<int>::max();
  const std::string invalid =
    "Lifetime moment order must be less than 2147483647.";
  REQUIRE(int_max == 2147483647);

  // The setter of the filter throws and leaves the filter unchanged
  auto* filter =
    dynamic_cast<LifetimeMomentFilter*>(Filter::create("lifetimemoment"));
  REQUIRE(filter);
  filter->set_order(2);
  try {
    filter->set_order(int_max);
    FAIL("set_order(INT_MAX) did not throw");
  } catch (const std::invalid_argument& e) {
    REQUIRE(std::string(e.what()) == invalid);
  }
  REQUIRE(filter->order() == 2);
  REQUIRE(filter->n_bins() == 3);

  int32_t index = model::filter_map.at(filter->id());
  auto check_refused = [&](int order) {
    set_errmsg("");
    REQUIRE(openmc_lifetime_moment_filter_set_order(index, int_max) ==
            OPENMC_E_INVALID_ARGUMENT);
    REQUIRE(err_msg() == invalid);
    int value = -1;
    REQUIRE(openmc_lifetime_moment_filter_get_order(index, &value) == 0);
    REQUIRE(value == order);
    REQUIRE(filter->n_bins() == order + 1);
  };

  // Through the C API, before the simulation is initialized
  check_refused(2);
  {
    // While it is initialized the order is not reported as a change
    SimulationInitialized initialized;
    check_refused(2);

    // The largest order with a number of bins that fits is a change
    set_errmsg("");
    REQUIRE(openmc_lifetime_moment_filter_set_order(index, int_max - 1) ==
            OPENMC_E_ALLOCATE);
    REQUIRE(err_msg() == "The order of a lifetime moment filter cannot be "
                         "changed while a simulation is initialized.");
    REQUIRE(filter->order() == 2);
  }

  // The largest order with a number of bins that fits is accepted
  REQUIRE(openmc_lifetime_moment_filter_set_order(index, int_max - 1) == 0);
  REQUIRE(filter->order() == int_max - 1);
  REQUIRE(filter->n_bins() == int_max);
  {
    SimulationInitialized initialized;
    check_refused(int_max - 1);
    REQUIRE(openmc_lifetime_moment_filter_set_order(index, int_max - 1) == 0);
    REQUIRE(filter->n_bins() == int_max);
  }
  check_refused(int_max - 1);
  REQUIRE(openmc_lifetime_moment_filter_set_order(index, 0) == 0);
  REQUIRE(filter->n_bins() == 1);
}
