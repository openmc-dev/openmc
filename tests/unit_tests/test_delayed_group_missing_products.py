"""Test delayed group bins that name no delayed neutron product.

A DelayedGroupFilter accepts groups 1 through 8 for every nuclide, but the
first fission reaction of a nuclide holds its delayed neutron products only
at the indices of the groups it has. In the NNDC library, U235 has six delayed
neutron products followed by a photon product, so group 7 names the photon
and group 8 names nothing. Am242 has no product besides prompt neutrons, and
Np239 has prompt neutrons and a photon. Such bins must score exactly zero
for both delayed-nu-fission and decay-rate, and must neither read the yield
or decay rate of another product nor read past the end of the products.

The same holds in multigroup mode for groups beyond those of the library.
"""

import numpy as np
import openmc
import openmc.mgxs
import pytest

from tests.testing_harness import config


GROUPS = [1, 2, 3, 4, 5, 6, 7, 8]
U235_GROUPS = [1, 2, 3, 4, 5, 6]
MISSING_GROUPS = [7, 8]
SCORES = ["delayed-nu-fission", "decay-rate"]
NUCLIDES = ["U235", "Am242", "Np239"]
NO_DELAYED_DATA = ["Am242", "Np239"]
MG_GROUPS = [1, 2]
MG_BETA = [0.02, 0.03]
MG_DECAY_RATE = [0.1, 1.0]


def build_model(survival_biasing):
    """Bare sphere of U235 with Am242 and Np239.

    Without survival biasing, delayed group tallies by nuclide use the
    tracklength and collision estimators, and the total uses the
    tracklength estimator. With survival biasing, one analog tally covers
    the nuclides and the total.
    """
    openmc.reset_auto_ids()
    material = openmc.Material()
    material.add_nuclide("U235", 0.90)
    material.add_nuclide("Am242", 0.05)
    material.add_nuclide("Np239", 0.05)
    material.set_density("g/cm3", 10.0)
    sphere = openmc.Sphere(r=10.0, boundary_type="vacuum")
    cell = openmc.Cell(region=-sphere, fill=material)

    model = openmc.Model(geometry=openmc.Geometry([cell]))
    model.settings.particles = 1000
    model.settings.batches = 10
    model.settings.inactive = 2
    model.settings.seed = 1
    model.settings.survival_biasing = survival_biasing

    if survival_biasing:
        tallies = [("analog", "analog", NUCLIDES + ["total"])]
    else:
        tallies = [
            ("tracklength", "tracklength", NUCLIDES),
            ("total", "tracklength", None),
            ("collision", "collision", NUCLIDES),
        ]
    for name, estimator, nuclides in tallies:
        tally = openmc.Tally(name=name)
        tally.filters = [openmc.DelayedGroupFilter(GROUPS)]
        if nuclides is not None:
            tally.nuclides = nuclides
        tally.scores = SCORES
        tally.estimator = estimator
        model.tallies.append(tally)

    return model


def run_model(model):
    kwargs = {"openmc_exec": config["exe"], "event_based": config["event"]}
    if config["mpi"]:
        kwargs["mpi_args"] = [config["mpiexec"], "-n", config["mpi_np"]]
    return model.run(**kwargs)


def by_group(tally, nuclide, score, value="mean"):
    """Map delayed group number to a tally value for one nuclide and score.

    The groups are read back from the filter stored in the statepoint.
    """
    groups = tally.find_filter(openmc.DelayedGroupFilter).bins
    values = tally.get_values(
        scores=[score], nuclides=[nuclide], value=value).ravel()
    assert len(values) == len(groups)
    return {int(group): v for group, v in zip(groups, values)}


def check_tallies(tallies, positive, total_pairs):
    """Check the delayed group bins of every tally.

    Parameters
    ----------
    tallies : list of openmc.Tally
        Tallies read from the statepoint
    positive : list of tuple
        (tally, nuclide) pairs whose groups 1-6 must be positive
    total_pairs : list of tuple
        ((tally, nuclide), (tally, nuclide)) pairs whose groups 1-6 must
        agree, the first naming the total

    """
    # Every result is finite: no bin picked up an undefined decay rate.
    for tally in tallies:
        assert np.all(np.isfinite(tally.mean)), tally.name
        assert np.all(np.isfinite(tally.std_dev)), tally.name

    # Guard against a vacuous pass: the groups U235 has are populated, and
    # nuclides without delayed neutron data add nothing to the total.
    for tally, nuclide in positive:
        for score in SCORES:
            mean = by_group(tally, nuclide, score)
            assert all(mean[g] > 0.0 for g in U235_GROUPS), (tally.name, score)
    for (tally_a, nuc_a), (tally_b, nuc_b) in total_pairs:
        for score in SCORES:
            a = by_group(tally_a, nuc_a, score)
            b = by_group(tally_b, nuc_b, score)
            for g in U235_GROUPS:
                assert a[g] == pytest.approx(b[g], rel=1e-10), (score, g)

    # Nuclides without delayed neutron data score zero in every group.
    for tally in tallies:
        if "Am242" not in tally.nuclides:
            continue
        for nuclide in NO_DELAYED_DATA:
            for score in SCORES:
                for value in ("mean", "std_dev"):
                    v = by_group(tally, nuclide, score, value)
                    assert all(v[g] == 0.0 for g in GROUPS), \
                        (tally.name, nuclide, score, value)

    # Groups 7 and 8 name the U235 photon and nothing, so they score zero,
    # for U235 and for the total.
    for tally in tallies:
        for nuclide in tally.nuclides:
            if nuclide not in ("U235", "total"):
                continue
            for score in SCORES:
                for value in ("mean", "std_dev"):
                    v = by_group(tally, nuclide, score, value)
                    assert all(v[g] == 0.0 for g in MISSING_GROUPS), \
                        (tally.name, nuclide, score, value)


def test_missing_products_nonanalog(run_in_tmpdir):
    """Tracklength and collision estimators, by nuclide and in total."""
    model = build_model(survival_biasing=False)
    sp_file = run_model(model)
    with openmc.StatePoint(sp_file) as sp:
        tracklength = sp.get_tally(name="tracklength")
        total = sp.get_tally(name="total")
        collision = sp.get_tally(name="collision")
    check_tallies(
        [tracklength, total, collision],
        positive=[(tracklength, "U235"), (collision, "U235")],
        total_pairs=[((total, "total"), (tracklength, "U235"))],
    )


def test_missing_products_survival_biasing(run_in_tmpdir):
    """Analog estimator with survival biasing, by nuclide and in total."""
    model = build_model(survival_biasing=True)
    sp_file = run_model(model)
    with openmc.StatePoint(sp_file) as sp:
        analog = sp.get_tally(name="analog")
    check_tallies(
        [analog],
        positive=[(analog, "U235")],
        total_pairs=[((analog, "total"), (analog, "U235"))],
    )


def build_mg_model(survival_biasing):
    """Bare sphere with a multigroup library that has two delayed groups.

    The data are given for two azimuthal angle bins and are the same in both.
    An unchecked group 3 or 4 of the first bin would read group 1 or 2 of the
    second bin.
    """
    openmc.reset_auto_ids()
    groups = openmc.mgxs.EnergyGroups([0.0, 20.0e6])
    xsdata = openmc.XSdata("fuel", groups, representation="angle",
                           num_delayed_groups=len(MG_GROUPS))
    xsdata.num_polar = 1
    xsdata.num_azimuthal = 2
    xsdata.order = 0

    def per_angle(values):
        return np.array([[values, values]])

    xsdata.set_total(per_angle([1.0]))
    xsdata.set_absorption(per_angle([0.5]))
    xsdata.set_scatter_matrix(per_angle([[[0.5]]]))
    xsdata.set_fission(per_angle([0.24]))
    xsdata.set_nu_fission(per_angle([0.6]))
    xsdata.set_chi(per_angle([1.0]))
    xsdata.set_beta(per_angle(MG_BETA))
    xsdata.set_decay_rate(per_angle(MG_DECAY_RATE))
    library = openmc.MGXSLibrary(groups, num_delayed_groups=len(MG_GROUPS))
    library.add_xsdata(xsdata)
    library.export_to_hdf5("mgxs.h5")

    material = openmc.Material()
    material.add_macroscopic("fuel")
    material.set_density("macro", 1.0)
    sphere = openmc.Sphere(r=10.0, boundary_type="vacuum")
    cell = openmc.Cell(region=-sphere, fill=material)

    model = openmc.Model(geometry=openmc.Geometry([cell]))
    model.materials = openmc.Materials([material])
    model.materials.cross_sections = "mgxs.h5"
    model.settings.energy_mode = "multi-group"
    model.settings.particles = 1000
    model.settings.batches = 10
    model.settings.inactive = 2
    model.settings.seed = 1
    model.settings.survival_biasing = survival_biasing

    if survival_biasing:
        estimators = ["analog"]
    else:
        estimators = ["tracklength", "collision", "analog"]
    for estimator in estimators:
        tally = openmc.Tally(name=estimator)
        tally.filters = [openmc.DelayedGroupFilter(GROUPS)]
        tally.nuclides = ["fuel", "total"]
        tally.scores = SCORES
        tally.estimator = estimator
        model.tallies.append(tally)

    return model


@pytest.mark.parametrize("survival_biasing", [False, True])
def test_missing_groups_multigroup(run_in_tmpdir, survival_biasing):
    """Groups beyond those of a multigroup library score zero."""
    model = build_mg_model(survival_biasing)
    sp_file = run_model(model)
    with openmc.StatePoint(sp_file) as sp:
        tallies = [sp.get_tally(name=t.name) for t in model.tallies]
        for tally in tallies:
            for score in SCORES:
                fuel = by_group(tally, "fuel", score)
                total = by_group(tally, "total", score)
                for g in GROUPS:
                    where = (tally.name, score, g)
                    if g in MG_GROUPS:
                        assert fuel[g] > 0.0, where
                        assert total[g] == pytest.approx(fuel[g], rel=1e-10), \
                            where
                    else:
                        assert fuel[g] == 0.0, where
                        assert total[g] == 0.0, where

            for nuclide in tally.nuclides:
                nu_fission = by_group(tally, nuclide, "delayed-nu-fission")
                decay_rate = by_group(tally, nuclide, "decay-rate")

                # Every estimator scores the decay rate of the library times
                # what it scores for delayed-nu-fission.
                for g, rate in zip(MG_GROUPS, MG_DECAY_RATE):
                    assert decay_rate[g] == pytest.approx(
                        rate * nu_fission[g], rel=1e-10), (tally.name, g)

                # The groups are in the ratio of their delayed fractions,
                # except when delayed neutrons are sampled and counted.
                if tally.name != "analog" or survival_biasing:
                    assert nu_fission[1] / nu_fission[2] == pytest.approx(
                        MG_BETA[0] / MG_BETA[1], rel=1e-10), tally.name
