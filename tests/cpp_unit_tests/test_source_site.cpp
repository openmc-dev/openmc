#include <cstddef>
#include <cstdint>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "openmc/constants.h"
#include "openmc/geometry.h"
#include "openmc/message_passing.h"
#include "openmc/particle.h"
#include "openmc/particle_data.h"
#include "openmc/particle_type.h"
#include "openmc/position.h"
#include "openmc/settings.h"

#ifdef OPENMC_MPI
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>

#include "openmc/initialize.h"
#endif

using namespace openmc;

namespace {

#ifdef OPENMC_MPI
// Set up MPI and the SourceSite datatype once for the whole test run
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

// Byte offset of a member of a site
template<typename T>
std::ptrdiff_t offset(const SourceSite& site, const T& member)
{
  return reinterpret_cast<const char*>(&member) -
         reinterpret_cast<const char*>(&site);
}

// The offsets of the SourceSite fields, in declaration order
struct Field {
  const char* name;
  std::ptrdiff_t offset;
};

std::vector<Field> fields(const SourceSite& s)
{
  return {{"r", offset(s, s.r)}, {"u", offset(s, s.u)}, {"E", offset(s, s.E)},
    {"time", offset(s, s.time)}, {"wgt", offset(s, s.wgt)},
    {"delayed_group", offset(s, s.delayed_group)},
    {"surf_id", offset(s, s.surf_id)}, {"particle", offset(s, s.particle)},
    {"parent_nuclide", offset(s, s.parent_nuclide)},
    {"parent_id", offset(s, s.parent_id)},
    {"progeny_id", offset(s, s.progeny_id)},
    {"wgt_born", offset(s, s.wgt_born)},
    {"wgt_ww_born", offset(s, s.wgt_ww_born)},
    {"n_split", offset(s, s.n_split)},
    {"n_collision", offset(s, s.n_collision)},
    {"lifetime", offset(s, s.lifetime)}, {"r_born", offset(s, s.r_born)},
    {"cell_born", offset(s, s.cell_born)},
    {"born_inherited", offset(s, s.born_inherited)}};
}

// Particle positions are stored in the coordinate levels, so give each
// particle one level while a test runs, and restore the setting afterwards
class BirthInheritance {
public:
  BirthInheritance()
    : n_coord_levels_ {model::n_coord_levels},
      inheritance_ {settings::secondary_birth_inheritance}
  {
    model::n_coord_levels = 1;
  }

  ~BirthInheritance()
  {
    model::n_coord_levels = n_coord_levels_;
    settings::secondary_birth_inheritance = inheritance_;
  }

private:
  int n_coord_levels_;
  bool inheritance_;
};

const Position R {1.0, 2.0, 3.0};
const Position R_BORN {-4.0, 5.0, -6.0};
constexpr int CELL_BORN {7};

void set_parent(Particle& p, ParticleType type)
{
  p.type() = type;
  p.wgt() = 1.0;
  p.r() = R;
  p.u() = {0.0, 0.0, 1.0};
  p.E() = 2.0e6;
  p.time() = 3.0e-6;
  p.lifetime() = 1.25e-6;
  p.delayed_group() = 2;
  p.r_born() = R_BORN;
  p.cell_born() = CELL_BORN;
}

void require_not_marked(const SourceSite& site)
{
  REQUIRE(site.born_inherited == 0);
  REQUIRE(site.r_born == Position {0.0, 0.0, 0.0});
  REQUIRE(site.cell_born == C_NONE);
}

// A site with a distinct value in every field, for site i of rank rank
SourceSite distinct_site(int rank, int i)
{
  double a = 100.0 * rank + 10.0 * i;
  SourceSite s;
  s.r = {a + 0.125, a + 0.25, a + 0.375};
  s.u = {0.5 + 1.0e-3 * a, 0.25, -0.125};
  s.E = 1.0e6 + a;
  s.time = 1.0e-6 * (a + 1.0);
  s.wgt = 0.5 + 1.0e-4 * a;
  s.delayed_group = 1 + 2 * rank + i;
  s.surf_id = -(3 + 5 * rank + i);
  s.particle = (i % 2 == 0) ? ParticleType::photon() : ParticleType::neutron();
  s.parent_nuclide = 40 + 3 * rank + i;
  s.parent_id = (int64_t {1} << 40) + 7 * rank + i;
  s.progeny_id = (int64_t {1} << 36) + 11 * rank + i;
  s.wgt_born = 0.75 + 1.0e-4 * a;
  s.wgt_ww_born = 0.0625 + 1.0e-5 * a;
  s.n_split = (int64_t {1} << 34) + 13 * rank + i;
  s.n_collision = 17 + 19 * rank + i;
  s.lifetime = 2.0e-7 * (a + 1.0);
  s.r_born = {-a - 0.5, -a - 0.75, -a - 0.875};
  s.cell_born = 31 + 37 * rank + i;
  s.born_inherited = 2 + 41 * rank + i;
  return s;
}

void require_equal(const SourceSite& x, const SourceSite& y)
{
  REQUIRE(x.r == y.r);
  REQUIRE(x.u == y.u);
  REQUIRE(x.E == y.E);
  REQUIRE(x.time == y.time);
  REQUIRE(x.wgt == y.wgt);
  REQUIRE(x.delayed_group == y.delayed_group);
  REQUIRE(x.surf_id == y.surf_id);
  REQUIRE(x.particle == y.particle);
  REQUIRE(x.parent_nuclide == y.parent_nuclide);
  REQUIRE(x.parent_id == y.parent_id);
  REQUIRE(x.progeny_id == y.progeny_id);
  REQUIRE(x.wgt_born == y.wgt_born);
  REQUIRE(x.wgt_ww_born == y.wgt_ww_born);
  REQUIRE(x.n_split == y.n_split);
  REQUIRE(x.n_collision == y.n_collision);
  REQUIRE(x.lifetime == y.lifetime);
  REQUIRE(x.r_born == y.r_born);
  REQUIRE(x.cell_born == y.cell_born);
  REQUIRE(x.born_inherited == y.born_inherited);
}

} // namespace

#ifdef OPENMC_MPI
CATCH_REGISTER_LISTENER(MPIListener)
#endif

TEST_CASE("SourceSite has the layout of its MPI datatype and ctypes mirror")
{
  // The openmc.lib ctypes structure and the MPI datatype mirror this layout;
  // the birth fields follow the lifetime, with no padding at the end
  SourceSite site;
  const std::vector<std::ptrdiff_t> expected {0, 24, 48, 56, 64, 72, 76, 80, 84,
    88, 96, 104, 112, 120, 128, 136, 144, 168, 172};
  auto layout = fields(site);
  REQUIRE(layout.size() == expected.size());
  for (std::size_t i = 0; i < layout.size(); ++i) {
    INFO(layout[i].name);
    REQUIRE(layout[i].offset == expected[i]);
  }
  REQUIRE(sizeof(SourceSite) == 176);
}

TEST_CASE("A default SourceSite carries no inherited birth")
{
  SourceSite site;
  require_not_marked(site);
}

TEST_CASE_METHOD(
  BirthInheritance, "Only neutrons banked by neutrons carry the parent's birth")
{
  for (bool on : {false, true}) {
    settings::secondary_birth_inheritance = on;
    INFO("secondary_birth_inheritance = " << on);

    Particle p;
    set_parent(p, ParticleType::neutron());
    // An (n,2n) neutron and a split neutron
    REQUIRE(p.create_secondary(p.wgt(), p.u(), p.E(), ParticleType::neutron()));
    p.split(0.5);
    // Other secondaries of the neutron
    REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::photon()));
    REQUIRE(
      p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::electron()));
    REQUIRE(
      p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::positron()));

    const auto& bank = p.local_secondary_bank();
    REQUIRE(bank.size() == 5);
    for (int i = 0; i < 2; ++i) {
      INFO("neutron site " << i);
      REQUIRE(bank[i].particle == ParticleType::neutron());
      REQUIRE(bank[i].r == R);
      REQUIRE(bank[i].lifetime == 1.25e-6);
      REQUIRE(bank[i].delayed_group == 2);
      if (on) {
        REQUIRE(bank[i].born_inherited == 1);
        REQUIRE(bank[i].r_born == R_BORN);
        REQUIRE(bank[i].cell_born == CELL_BORN);
      } else {
        require_not_marked(bank[i]);
      }
    }
    for (int i = 2; i < 5; ++i) {
      INFO("site " << i);
      require_not_marked(bank[i]);
    }

    // A photon: its split copies, its photoneutrons and its electrons
    Particle q;
    set_parent(q, ParticleType::photon());
    q.split(0.5);
    REQUIRE(q.create_secondary(q.wgt(), q.u(), 1.0e6, ParticleType::neutron()));
    REQUIRE(
      q.create_secondary(q.wgt(), q.u(), 1.0e6, ParticleType::electron()));
    REQUIRE(q.local_secondary_bank().size() == 3);
    for (const auto& site : q.local_secondary_bank()) {
      require_not_marked(site);
    }
  }
}

TEST_CASE_METHOD(
  BirthInheritance, "A marked site restores its birth only with the setting")
{
  SourceSite marked {};
  marked.r = R;
  marked.r_born = R_BORN;
  marked.cell_born = CELL_BORN;
  marked.born_inherited = 1;
  marked.delayed_group = 3;

  // The marker decides, not the values of the birth fields
  SourceSite unmarked = marked;
  unmarked.born_inherited = 0;

  for (bool on : {false, true}) {
    settings::secondary_birth_inheritance = on;
    INFO("secondary_birth_inheritance = " << on);

    Particle p;
    p.from_source(&marked);
    REQUIRE(p.r() == R);
    REQUIRE(p.delayed_group() == 3);
    if (on) {
      REQUIRE(p.r_born() == R_BORN);
      REQUIRE(p.cell_born() == CELL_BORN);
    } else {
      REQUIRE(p.r_born() == R);
      REQUIRE(p.cell_born() == C_NONE);
    }

    Particle q;
    q.from_source(&unmarked);
    REQUIRE(q.r_born() == R);
    REQUIRE(q.cell_born() == C_NONE);
    REQUIRE(q.delayed_group() == 3);
  }
}

#ifdef OPENMC_MPI
TEST_CASE("The MPI datatype of SourceSite lists every field")
{
  int n_integers, n_addresses, n_datatypes, combiner;
  MPI_Type_get_envelope(
    mpi::source_site, &n_integers, &n_addresses, &n_datatypes, &combiner);
  REQUIRE(combiner == MPI_COMBINER_STRUCT);

  SourceSite site;
  auto layout = fields(site);
  const int n = static_cast<int>(layout.size());
  REQUIRE(n_integers == n + 1);
  REQUIRE(n_addresses == n);
  REQUIRE(n_datatypes == n);

  std::vector<int> integers(n_integers);
  std::vector<MPI_Aint> addresses(n_addresses);
  std::vector<MPI_Datatype> datatypes(n_datatypes);
  MPI_Type_get_contents(mpi::source_site, n_integers, n_addresses, n_datatypes,
    integers.data(), addresses.data(), datatypes.data());

  const std::vector<int> blocks {
    3, 3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 1, 1};
  const std::vector<MPI_Datatype> types {MPI_DOUBLE, MPI_DOUBLE, MPI_DOUBLE,
    MPI_DOUBLE, MPI_DOUBLE, MPI_INT, MPI_INT, MPI_INT, MPI_INT, MPI_INT64_T,
    MPI_INT64_T, MPI_DOUBLE, MPI_DOUBLE, MPI_INT64_T, MPI_INT, MPI_DOUBLE,
    MPI_DOUBLE, MPI_INT, MPI_INT};
  REQUIRE(integers[0] == n);
  for (int i = 0; i < n; ++i) {
    INFO(layout[i].name);
    REQUIRE(integers[i + 1] == blocks[i]);
    REQUIRE(addresses[i] == layout[i].offset);
    REQUIRE(datatypes[i] == types[i]);
  }

  // Arrays of sites are sent, so the extent is the size of the struct, and
  // the last field ends there
  MPI_Aint lb, extent, true_lb, true_extent;
  MPI_Type_get_extent(mpi::source_site, &lb, &extent);
  MPI_Type_get_true_extent(mpi::source_site, &true_lb, &true_extent);
  REQUIRE(lb == 0);
  REQUIRE(extent == static_cast<MPI_Aint>(sizeof(SourceSite)));
  REQUIRE(true_lb == 0);
  REQUIRE(true_extent == static_cast<MPI_Aint>(sizeof(SourceSite)));
}

TEST_CASE("Sites keep every field when sent to another rank")
{
  // Each rank sends its sites to the next rank (to itself on one rank)
  constexpr int N_SITES {5};
  std::vector<SourceSite> sent, received(N_SITES);
  for (int i = 0; i < N_SITES; ++i) {
    sent.push_back(distinct_site(mpi::rank, i));
  }
  int next = (mpi::rank + 1) % mpi::n_procs;
  int previous = (mpi::rank + mpi::n_procs - 1) % mpi::n_procs;
  MPI_Sendrecv(sent.data(), N_SITES, mpi::source_site, next, 0, received.data(),
    N_SITES, mpi::source_site, previous, 0, mpi::intracomm, MPI_STATUS_IGNORE);
  for (int i = 0; i < N_SITES; ++i) {
    INFO("site " << i << " from rank " << previous);
    require_equal(received[i], distinct_site(previous, i));
  }
}
#endif
