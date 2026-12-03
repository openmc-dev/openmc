#include <cstdint>

#include <catch2/catch_test_macros.hpp>

#include "openmc/bank.h"
#include "openmc/constants.h"
#include "openmc/geometry.h"
#include "openmc/message_passing.h"
#include "openmc/particle.h"
#include "openmc/particle_data.h"
#include "openmc/particle_type.h"
#include "openmc/settings.h"
#include "openmc/shared_array.h"
#include "openmc/vector.h"

#ifdef OPENMC_MPI
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>

#include "openmc/initialize.h"
#endif

using namespace openmc;

namespace {

#ifdef OPENMC_MPI
// Set up MPI and the SourceSite datatype as openmc_init() does, once for the
// whole test run
class MPIListener : public Catch::EventListenerBase {
public:
  using Catch::EventListenerBase::EventListenerBase;

  void testRunStarting(const Catch::TestRunInfo&) override
  {
    initialize_mpi(MPI_COMM_WORLD);
  }

  void testRunEnded(const Catch::TestRunStats&) override
  {
    MPI_Type_free(&mpi::source_site);
    MPI_Type_free(&mpi::collision_track_site);
    MPI_Finalize();
  }
};
#endif

// Settings of a fixed-source run with a shared secondary bank. Particle
// positions are stored in the coordinate levels, so each particle gets one.
class SharedSecondaryBank {
public:
  SharedSecondaryBank()
    : n_coord_levels_ {model::n_coord_levels}, run_mode_ {settings::run_mode},
      shared_ {settings::use_shared_secondary_bank}
  {
    model::n_coord_levels = 1;
    settings::run_mode = RunMode::FIXED_SOURCE;
    settings::use_shared_secondary_bank = true;
  }

  ~SharedSecondaryBank()
  {
    model::n_coord_levels = n_coord_levels_;
    settings::run_mode = run_mode_;
    settings::use_shared_secondary_bank = shared_;
  }

private:
  int n_coord_levels_;
  RunMode run_mode_;
  bool shared_;
};

// Each state of the parent neutron banks these secondaries, in this order
constexpr int N_PARENT_STATES {4};
const ParticleType SECONDARY_TYPES[] {ParticleType::neutron(),
  ParticleType::neutron(), ParticleType::photon(), ParticleType::electron(),
  ParticleType::positron()};
constexpr int N_SECONDARIES {5};

// Clock of the parent neutron in state i. The lifetime differs from the time,
// which also counts the time before the birth of the neutron's generation.
double parent_lifetime(int64_t i)
{
  return 1.25e-6 * (i + 1);
}

double parent_time(int64_t i)
{
  return 3.0e-6 + parent_lifetime(i);
}

} // namespace

#ifdef OPENMC_MPI
CATCH_REGISTER_LISTENER(MPIListener)

TEST_CASE("The MPI datatype of SourceSite spans the whole struct")
{
  // Banks are sent as arrays of SourceSite, so the datatype must have the
  // extent of the struct
  MPI_Aint lb, extent;
  MPI_Type_get_extent(mpi::source_site, &lb, &extent);
  REQUIRE(lb == 0);
  REQUIRE(extent == static_cast<MPI_Aint>(sizeof(SourceSite)));

  MPI_Aint true_lb, true_extent;
  MPI_Type_get_true_extent(mpi::source_site, &true_lb, &true_extent);
  REQUIRE(true_lb == 0);
  REQUIRE(true_extent == static_cast<MPI_Aint>(sizeof(SourceSite)));
}

TEST_CASE("The MPI datatype of SourceSite lists every field with its type")
{
  // Each field of the struct, in order, with its offset, number of elements
  // and MPI type
  SourceSite s;
  auto offset = [&s](const void* field) {
    return static_cast<MPI_Aint>(
      static_cast<const char*>(field) - reinterpret_cast<const char*>(&s));
  };
  struct Field {
    const char* name;
    MPI_Aint offset;
    int block;
    MPI_Datatype type;
  };
  const Field fields[] {{"r", offset(&s.r), 3, MPI_DOUBLE},
    {"u", offset(&s.u), 3, MPI_DOUBLE}, {"E", offset(&s.E), 1, MPI_DOUBLE},
    {"time", offset(&s.time), 1, MPI_DOUBLE},
    {"wgt", offset(&s.wgt), 1, MPI_DOUBLE},
    {"delayed_group", offset(&s.delayed_group), 1, MPI_INT},
    {"surf_id", offset(&s.surf_id), 1, MPI_INT},
    {"particle", offset(&s.particle), 1, MPI_INT},
    {"parent_nuclide", offset(&s.parent_nuclide), 1, MPI_INT},
    {"parent_id", offset(&s.parent_id), 1, MPI_INT64_T},
    {"progeny_id", offset(&s.progeny_id), 1, MPI_INT64_T},
    {"wgt_born", offset(&s.wgt_born), 1, MPI_DOUBLE},
    {"wgt_ww_born", offset(&s.wgt_ww_born), 1, MPI_DOUBLE},
    {"n_split", offset(&s.n_split), 1, MPI_INT64_T},
    {"n_collision", offset(&s.n_collision), 1, MPI_INT},
    {"lifetime", offset(&s.lifetime), 1, MPI_DOUBLE},
    {"r_born", offset(&s.r_born), 3, MPI_DOUBLE},
    {"cell_born", offset(&s.cell_born), 1, MPI_INT},
    {"born_inherited", offset(&s.born_inherited), 1, MPI_INT}};
  const int n_fields = sizeof(fields) / sizeof(fields[0]);

  // The last field ends at the end of the struct, so no field is missing at
  // the end of this list
  REQUIRE(fields[n_fields - 1].offset + static_cast<MPI_Aint>(sizeof(int)) ==
          static_cast<MPI_Aint>(sizeof(SourceSite)));

  int n_ints, n_addresses, n_types, combiner;
  MPI_Type_get_envelope(
    mpi::source_site, &n_ints, &n_addresses, &n_types, &combiner);
  REQUIRE(combiner == MPI_COMBINER_STRUCT);
  REQUIRE(n_types == n_fields);
  REQUIRE(n_addresses == n_fields);
  REQUIRE(n_ints == n_fields + 1);

  vector<int> ints(n_ints);
  vector<MPI_Aint> addresses(n_addresses);
  vector<MPI_Datatype> types(n_types);
  MPI_Type_get_contents(mpi::source_site, n_ints, n_addresses, n_types,
    ints.data(), addresses.data(), types.data());
  REQUIRE(ints[0] == n_fields);
  for (int i = 0; i < n_fields; ++i) {
    INFO("SourceSite::" << fields[i].name);
    CHECK(ints[i + 1] == fields[i].block);
    CHECK(addresses[i] == fields[i].offset);
    CHECK(types[i] == fields[i].type);
  }
}
#endif

TEST_CASE_METHOD(SharedSecondaryBank,
  "Sites sent through the shared secondary bank keep every field")
{
  // Sites with a distinct value in every field are banked on the first rank
  // and redistributed across ranks
  constexpr int64_t n_sites {6};
  auto make_site = [](int64_t i) {
    SourceSite site;
    double x = static_cast<double>(i);
    site.r = {1.0 + x, 2.0 + x, 3.0 + x};
    site.u = {0.0, 0.6, 0.8};
    site.E = 1.0e6 + x;
    site.time = 2.0e-6 + 1.0e-7 * x;
    site.wgt = 0.5 + 0.01 * x;
    site.delayed_group = 1 + static_cast<int>(i);
    site.surf_id = 10 + static_cast<int>(i);
    site.particle = ParticleType::neutron();
    site.parent_nuclide = 20 + static_cast<int>(i);
    site.parent_id = 30 + i;
    site.progeny_id = i;
    site.wgt_born = 0.25 + x;
    site.wgt_ww_born = 0.125 + x;
    site.n_split = 40 + i;
    site.n_collision = 50 + static_cast<int>(i);
    site.lifetime = 1.25e-6 + 1.0e-8 * x;
    site.r_born = {-1.0 - x, -2.0 - x, -3.0 - x};
    site.cell_born = 70 + static_cast<int>(i);
    site.born_inherited = 1;
    return site;
  };

  SharedArray<SourceSite> bank;
  if (mpi::rank == 0) {
    for (int64_t i = 0; i < n_sites; ++i) {
      bank.thread_unsafe_append(make_site(i));
    }
  }
  REQUIRE(synchronize_global_secondary_bank(bank) == n_sites);
  int64_t share =
    n_sites / mpi::n_procs + (mpi::rank < n_sites % mpi::n_procs ? 1 : 0);
  REQUIRE(bank.size() == share);

  for (int64_t j = 0; j < bank.size(); ++j) {
    const auto& site = bank[j];
    REQUIRE(site.progeny_id >= 0);
    REQUIRE(site.progeny_id < n_sites);
    const SourceSite expected = make_site(site.progeny_id);
    CHECK(site.r == expected.r);
    CHECK(site.u == expected.u);
    CHECK(site.E == expected.E);
    CHECK(site.time == expected.time);
    CHECK(site.wgt == expected.wgt);
    CHECK(site.delayed_group == expected.delayed_group);
    CHECK(site.surf_id == expected.surf_id);
    CHECK(site.particle == expected.particle);
    CHECK(site.parent_nuclide == expected.parent_nuclide);
    CHECK(site.parent_id == expected.parent_id);
    CHECK(site.progeny_id == expected.progeny_id);
    CHECK(site.wgt_born == expected.wgt_born);
    CHECK(site.wgt_ww_born == expected.wgt_ww_born);
    CHECK(site.n_split == expected.n_split);
    CHECK(site.n_collision == expected.n_collision);
    CHECK(site.lifetime == expected.lifetime);
    CHECK(site.r_born == expected.r_born);
    CHECK(site.cell_born == expected.cell_born);
    CHECK(site.born_inherited == expected.born_inherited);
  }
}

TEST_CASE_METHOD(SharedSecondaryBank,
  "Neutrons revived from the shared secondary bank keep their lifetime")
{
  // All secondaries are banked on the first rank, so with more than one rank
  // the bank is redistributed across ranks before they are transported
  SharedArray<SourceSite> bank;
  if (mpi::rank == 0) {
    Particle p;
    p.type() = ParticleType::neutron();
    p.wgt() = 1.0;
    p.r() = {1.0, 2.0, 3.0};
    p.u() = {0.0, 0.0, 1.0};
    p.E() = 2.0e6;
    for (int i = 0; i < N_PARENT_STATES; ++i) {
      p.time() = parent_time(i);
      p.lifetime() = parent_lifetime(i);
      // A neutron split by a weight window
      p.split(0.5);
      // An extra neutron of an (n,2n) reaction, then the other particles
      for (int k = 1; k < N_SECONDARIES; ++k) {
        CHECK(p.create_secondary(1.0, p.u(), 1.0e6, SECONDARY_TYPES[k]));
      }
    }
    for (const auto& site : p.local_secondary_bank()) {
      bank.thread_unsafe_append(site);
    }
  }

  const int64_t n_sites = N_PARENT_STATES * N_SECONDARIES;
  int64_t n_total = synchronize_global_secondary_bank(bank);
  REQUIRE(n_total == n_sites);

  // Every rank receives its share of the bank
  int64_t share =
    n_sites / mpi::n_procs + (mpi::rank < n_sites % mpi::n_procs ? 1 : 0);
  REQUIRE(bank.size() == share);

  // One particle revives all sites, as in the transport loop
  Particle q;
  q.lifetime() = -1.0;
  for (int64_t j = 0; j < bank.size(); ++j) {
    const auto& site = bank[j];
    int64_t i = site.progeny_id / N_SECONDARIES;
    int k = site.progeny_id % N_SECONDARIES;
    REQUIRE(site.progeny_id >= 0);
    REQUIRE(i < N_PARENT_STATES);

    q.event_revive_from_secondary(site);
    REQUIRE(q.type() == SECONDARY_TYPES[k]);
    REQUIRE(q.time() == parent_time(i));
    if (q.type().is_neutron()) {
      REQUIRE(q.lifetime() == parent_lifetime(i));
    } else {
      REQUIRE(q.lifetime() == 0.0);
    }
  }

  // A site that is not a secondary, such as a fission site or an external
  // source site, starts a new clock
  SourceSite site;
  site.particle = ParticleType::neutron();
  site.r = {1.0, 2.0, 3.0};
  site.u = {0.0, 0.0, 1.0};
  site.E = 2.0e6;
  site.time = 5.0e-6;
  q.lifetime() = 1.0e-6;
  q.event_revive_from_secondary(site);
  REQUIRE(q.time() == 5.0e-6);
  REQUIRE(q.lifetime() == 0.0);
}

TEST_CASE_METHOD(SharedSecondaryBank,
  "Neutrons revived from the shared secondary bank keep their delayed group")
{
  // Neutrons born from precursors of delayed groups 1 to N_PARENT_STATES bank
  // the secondaries of SECONDARY_TYPES on the first rank. Then a photon banks a
  // split photon and a neutron. It is given a nonzero delayed group, which
  // transport never gives a photon, so that a copy of it would show.
  const int64_t n_neutron_parent_sites = N_PARENT_STATES * N_SECONDARIES;
  const int64_t n_sites = n_neutron_parent_sites + 2;
  SharedArray<SourceSite> bank;
  if (mpi::rank == 0) {
    Particle p;
    p.type() = ParticleType::neutron();
    p.wgt() = 1.0;
    p.r() = {1.0, 2.0, 3.0};
    p.u() = {0.0, 0.0, 1.0};
    p.E() = 2.0e6;
    for (int i = 0; i < N_PARENT_STATES; ++i) {
      p.delayed_group() = i + 1;
      p.split(0.5);
      for (int k = 1; k < N_SECONDARIES; ++k) {
        CHECK(p.create_secondary(1.0, p.u(), 1.0e6, SECONDARY_TYPES[k]));
      }
    }
    p.type() = ParticleType::photon();
    p.delayed_group() = N_PARENT_STATES + 1;
    p.split(0.5);
    CHECK(p.create_secondary(1.0, p.u(), 1.0e6, ParticleType::neutron()));
    for (const auto& site : p.local_secondary_bank()) {
      bank.thread_unsafe_append(site);
    }
  }

  int64_t n_total = synchronize_global_secondary_bank(bank);
  REQUIRE(n_total == n_sites);
  int64_t share =
    n_sites / mpi::n_procs + (mpi::rank < n_sites % mpi::n_procs ? 1 : 0);
  REQUIRE(bank.size() == share);

  Particle q;
  for (int64_t j = 0; j < bank.size(); ++j) {
    const auto& site = bank[j];
    int64_t id = site.progeny_id;
    REQUIRE(id >= 0);
    REQUIRE(id < n_sites);

    // Only the neutrons banked by a neutron take its delayed group
    ParticleType type;
    int group = 0;
    if (id < n_neutron_parent_sites) {
      type = SECONDARY_TYPES[id % N_SECONDARIES];
      if (type.is_neutron()) {
        group = static_cast<int>(id / N_SECONDARIES) + 1;
      }
    } else if (id == n_neutron_parent_sites) {
      type = ParticleType::photon();
    } else {
      type = ParticleType::neutron();
    }
    REQUIRE(site.particle == type);
    REQUIRE(site.delayed_group == group);

    q.delayed_group() = -1;
    q.event_revive_from_secondary(site);
    REQUIRE(q.type() == type);
    REQUIRE(q.delayed_group() == group);
  }

  // A site that is not a secondary, such as a fission site, sets its own
  // delayed group
  SourceSite site;
  site.particle = ParticleType::neutron();
  site.r = {1.0, 2.0, 3.0};
  site.u = {0.0, 0.0, 1.0};
  site.E = 2.0e6;
  site.delayed_group = 2;
  q.delayed_group() = -1;
  q.event_revive_from_secondary(site);
  REQUIRE(q.delayed_group() == 2);
}
