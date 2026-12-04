#include <catch2/catch_test_macros.hpp>

#include "openmc/geometry.h"
#include "openmc/particle.h"
#include "openmc/particle_data.h"
#include "openmc/particle_type.h"
#include "openmc/settings.h"

namespace {

// Particle positions are stored in the coordinate levels, so give each particle
// one level while a test runs
class OneCoordLevel {
public:
  OneCoordLevel() : n_coord_levels_ {openmc::model::n_coord_levels}
  {
    openmc::model::n_coord_levels = 1;
  }
  ~OneCoordLevel() { openmc::model::n_coord_levels = n_coord_levels_; }

private:
  int n_coord_levels_;
};

void set_state(openmc::Particle& p, openmc::ParticleType type)
{
  p.type() = type;
  p.wgt() = 1.0;
  p.r() = {1.0, 2.0, 3.0};
  p.u() = {0.0, 0.0, 1.0};
  p.E() = 2.0e6;
  p.time() = 3.0e-6;
  p.lifetime() = 1.25e-6;
}

} // namespace

TEST_CASE("A source site starts with a zero lifetime and delayed group")
{
  openmc::SourceSite site {};
  REQUIRE(site.lifetime == 0.0);
  REQUIRE(site.delayed_group == 0);
}

TEST_CASE_METHOD(
  OneCoordLevel, "Secondary and split neutrons keep the lifetime")
{
  using namespace openmc;

  Particle p;
  set_state(p, ParticleType::neutron());

  // A neutron from a reaction such as (n,2n)
  REQUIRE(p.create_secondary(p.wgt(), p.u(), p.E(), ParticleType::neutron()));
  // A neutron split by a weight window
  p.split(0.5);

  // Photons start their own clock
  REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::photon()));
  p.type() = ParticleType::photon();
  p.split(0.5);

  // A neutron produced by a photon does not continue a neutron generation
  REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::neutron()));

  const auto& bank = p.local_secondary_bank();
  REQUIRE(bank.size() == 5);
  for (int i = 0; i < 2; ++i) {
    REQUIRE(bank[i].particle == ParticleType::neutron());
    REQUIRE(bank[i].lifetime == 1.25e-6);
    REQUIRE(bank[i].time == 3.0e-6);
  }
  for (int i = 2; i < 4; ++i) {
    REQUIRE(bank[i].particle == ParticleType::photon());
    REQUIRE(bank[i].lifetime == 0.0);
    REQUIRE(bank[i].time == 3.0e-6);
  }
  REQUIRE(bank[4].particle == ParticleType::neutron());
  REQUIRE(bank[4].lifetime == 0.0);
  REQUIRE(bank[4].time == 3.0e-6);

  // A particle started from a banked site resumes the banked lifetime
  for (const auto& site : bank) {
    Particle q;
    q.lifetime() = -1.0;
    q.from_source(&site);
    REQUIRE(q.lifetime() == site.lifetime);
    REQUIRE(q.time() == site.time);
  }
}

TEST_CASE_METHOD(
  OneCoordLevel, "Secondary and split neutrons keep the delayed group")
{
  using namespace openmc;

  // A neutron born from a precursor of delayed group 4
  Particle p;
  set_state(p, ParticleType::neutron());
  p.delayed_group() = 4;

  // A neutron from a reaction such as (n,2n), and a split neutron
  REQUIRE(p.create_secondary(p.wgt(), p.u(), p.E(), ParticleType::neutron()));
  p.split(0.5);

  // Photons, and a neutron produced by a photon, are not delayed neutrons
  REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::photon()));
  p.type() = ParticleType::photon();
  p.split(0.5);
  REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::neutron()));

  const auto& bank = p.local_secondary_bank();
  REQUIRE(bank.size() == 5);
  for (int i = 0; i < 2; ++i) {
    REQUIRE(bank[i].particle == ParticleType::neutron());
    REQUIRE(bank[i].delayed_group == 4);
  }
  for (int i = 2; i < 4; ++i) {
    REQUIRE(bank[i].particle == ParticleType::photon());
    REQUIRE(bank[i].delayed_group == 0);
  }
  REQUIRE(bank[4].particle == ParticleType::neutron());
  REQUIRE(bank[4].delayed_group == 0);

  // A particle started or revived from a banked site resumes its delayed group
  for (const auto& site : bank) {
    Particle q;
    q.delayed_group() = -1;
    q.from_source(&site);
    REQUIRE(q.delayed_group() == site.delayed_group);

    Particle r;
    r.delayed_group() = -1;
    r.event_revive_from_secondary(site);
    REQUIRE(r.delayed_group() == site.delayed_group);
  }
}

namespace {

// Enable or disable <secondary_birth_inheritance> while a test runs
class BirthInheritance : public OneCoordLevel {
public:
  explicit BirthInheritance(bool on)
    : inherit_ {openmc::settings::secondary_birth_inheritance}
  {
    openmc::settings::secondary_birth_inheritance = on;
  }
  ~BirthInheritance()
  {
    openmc::settings::secondary_birth_inheritance = inherit_;
  }

private:
  bool inherit_;
};

class BirthInheritanceOn : public BirthInheritance {
public:
  BirthInheritanceOn() : BirthInheritance(true) {}
};

class BirthInheritanceOff : public BirthInheritance {
public:
  BirthInheritanceOff() : BirthInheritance(false) {}
};

// A neutron born at (4, 5, 6) in cell 7 that has moved to (1, 2, 3), and the
// sites it banks: a neutron from a reaction such as (n,2n), a split neutron,
// a photon, a split photon, and a neutron produced by a photon
const openmc::Position BIRTH_POSITION {4.0, 5.0, 6.0};
constexpr int BIRTH_CELL {7};

void bank_secondaries(openmc::Particle& p)
{
  using namespace openmc;
  set_state(p, ParticleType::neutron());
  p.r_born() = BIRTH_POSITION;
  p.cell_born() = BIRTH_CELL;
  REQUIRE(p.create_secondary(p.wgt(), p.u(), p.E(), ParticleType::neutron()));
  p.split(0.5);
  REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::photon()));
  p.type() = ParticleType::photon();
  p.split(0.5);
  REQUIRE(p.create_secondary(p.wgt(), p.u(), 1.0e6, ParticleType::neutron()));
  REQUIRE(p.local_secondary_bank().size() == 5);
}

void require_not_marked(const openmc::SourceSite& site)
{
  REQUIRE(site.born_inherited == 0);
  REQUIRE(site.r_born == openmc::Position {});
  REQUIRE(site.cell_born == openmc::C_NONE);
}

} // namespace

TEST_CASE("A source site does not inherit a birth position or cell")
{
  openmc::SourceSite site {};
  require_not_marked(site);
}

TEST_CASE_METHOD(BirthInheritanceOn,
  "With birth inheritance, secondary and split neutrons keep the birth")
{
  using namespace openmc;

  Particle p;
  bank_secondaries(p);
  const auto& bank = p.local_secondary_bank();

  // Only the neutrons banked by a neutron are marked
  for (int i = 0; i < 2; ++i) {
    REQUIRE(bank[i].particle == ParticleType::neutron());
    REQUIRE(bank[i].born_inherited == 1);
    REQUIRE(bank[i].r_born == BIRTH_POSITION);
    REQUIRE(bank[i].cell_born == BIRTH_CELL);
  }
  for (int i = 2; i < 5; ++i) {
    require_not_marked(bank[i]);
  }

  // A particle started or revived from a marked site takes the birth position
  // and cell of the site, and from any other site its own position and no cell
  for (int i = 0; i < 5; ++i) {
    const auto& site = bank[i];
    Particle q;
    q.from_source(&site);
    Particle r;
    r.event_revive_from_secondary(site);
    for (const Particle* s : {&q, &r}) {
      if (i < 2) {
        REQUIRE(s->r_born() == BIRTH_POSITION);
        REQUIRE(s->cell_born() == BIRTH_CELL);
      } else {
        REQUIRE(s->r_born() == site.r);
        REQUIRE(s->cell_born() == C_NONE);
      }
    }
  }

  // A site that is not marked, such as a fission site, is not read for its
  // birth position or cell even if they are set
  SourceSite site;
  site.particle = ParticleType::neutron();
  site.r = {1.0, 2.0, 3.0};
  site.u = {0.0, 0.0, 1.0};
  site.E = 2.0e6;
  site.r_born = BIRTH_POSITION;
  site.cell_born = BIRTH_CELL;
  Particle q;
  q.from_source(&site);
  REQUIRE(q.r_born() == site.r);
  REQUIRE(q.cell_born() == C_NONE);

  // A neutron split before its first cell search passes no birth cell
  Particle u;
  set_state(u, ParticleType::neutron());
  u.r_born() = BIRTH_POSITION;
  u.cell_born() = C_NONE;
  u.split(0.5);
  REQUIRE(u.local_secondary_bank()[0].born_inherited == 1);
  REQUIRE(u.local_secondary_bank()[0].r_born == BIRTH_POSITION);
  REQUIRE(u.local_secondary_bank()[0].cell_born == C_NONE);
}

TEST_CASE_METHOD(BirthInheritanceOff,
  "Without birth inheritance, banked neutrons restart the birth")
{
  using namespace openmc;

  // No site is marked
  Particle p;
  bank_secondaries(p);
  for (const auto& site : p.local_secondary_bank()) {
    require_not_marked(site);
    Particle q;
    q.from_source(&site);
    REQUIRE(q.r_born() == site.r);
    REQUIRE(q.cell_born() == C_NONE);
  }

  // A marked site is ignored
  SourceSite site;
  site.particle = ParticleType::neutron();
  site.r = {1.0, 2.0, 3.0};
  site.u = {0.0, 0.0, 1.0};
  site.E = 2.0e6;
  site.r_born = BIRTH_POSITION;
  site.cell_born = BIRTH_CELL;
  site.born_inherited = 1;
  Particle q;
  q.from_source(&site);
  REQUIRE(q.r_born() == site.r);
  REQUIRE(q.cell_born() == C_NONE);
}
