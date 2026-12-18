"""Tests for the CRAM depletion solver."""

import numpy as np
import pytest
import scipy.sparse as sp
from pytest import approx
from scipy.linalg import expm

from openmc.exceptions import InvalidArgumentError
from openmc.lib.deplete import cram_solve


@pytest.mark.parametrize("order", [16, 48])
def test_cram_solve(order):
    """Compare both orders with a Mathematica reference."""
    A = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    result = cram_solve(A, np.ones(2), 0.1, order=order)
    assert result == approx([0.904837418035960, 0.576799023327476])


def test_cram_defaults():
    A = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    n0 = np.ones(2)
    expected = cram_solve(A, n0, 1.0, substeps=1, order=48)
    np.testing.assert_array_equal(cram_solve(A, n0, 1.0), expected)
    with pytest.raises(TypeError):
        cram_solve(A, n0, 1.0, 1, 48)


@pytest.mark.parametrize("order", [16, 48])
def test_substeps2_matches_two_half_steps(order):
    """The fourth positional argument controls substeps for either order."""
    A = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    n0 = np.ones(2)
    half = cram_solve(A, n0, 0.5, order=order)
    expected = cram_solve(A, half, 0.5, order=order)
    assert cram_solve(A, n0, 1.0, 2, order=order) == approx(expected, rel=1e-12)


@pytest.mark.parametrize("substeps", [0, -1])
def test_invalid_substeps(substeps):
    """substeps must be a positive integer at call time."""
    x = np.array([1.0, 1.0])
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])

    with pytest.raises(ValueError, match="substeps"):
        cram_solve(mat, x, 0.1, substeps=substeps)


@pytest.mark.parametrize("order", [0, 1, 32, 64])
def test_invalid_order(order):
    """cram_solve must reject unsupported orders."""
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    x = np.array([1.0, 1.0])

    with pytest.raises(ValueError, match="order"):
        cram_solve(mat, x, 0.1, order=order)


def test_substeps_self_convergence():
    """Increasing substeps converges toward reference solution.

    Uses CRAM16 where substep convergence is visible.
    """
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    x = np.array([1.0, 1.0])
    dt = 50.0

    n_ref = cram_solve(mat, x, dt, order=16, substeps=128)

    prev_err = np.inf
    for substeps in [1, 2, 4, 8, 16]:
        n_sub = cram_solve(mat, x, dt, order=16, substeps=substeps)
        err = np.linalg.norm(n_sub - n_ref) / np.linalg.norm(n_ref)
        assert err < prev_err
        prev_err = err


def test_cram_dimensions():
    for shape in [(2, 1), (2, 3)]:
        with pytest.raises(ValueError, match="square"):
            cram_solve(sp.csc_array(shape), np.ones(2), 1.0)

    for shape in [(1,), (3,), (2, 1)]:
        with pytest.raises(ValueError, match="n0"):
            cram_solve(sp.csc_array((2, 2)), np.ones(shape), 1.0)


def test_cram_invalid_row_index():
    A = sp.csc_array([[-1.0]])
    A.indices[0] = 1
    with pytest.raises(InvalidArgumentError, match="row index"):
        cram_solve(A, np.ones(1), 1.0)


def test_cram_input_layout():
    # One parent decays into a stable daughter. Split the production rate
    # between two unsorted entries and use a strided initial composition.
    A = sp.csc_array(([0.5, -1., 0.5], [1, 0, 1], [0, 3, 3]), shape=(2, 2))
    n0 = np.array([1., 2., 0.])[::2]
    expected = [np.exp(-1.), 1. - np.exp(-1.)]
    assert cram_solve(A, n0, 1.) == approx(expected)
    np.testing.assert_array_equal(A.indices, [1, 0, 1])
    np.testing.assert_array_equal(A.data, [0.5, -1., 0.5])
    assert cram_solve(A.tocsr(), n0, 1.) == approx(expected)


@pytest.mark.parametrize("order", [16, 48])
def test_cram_large_decay_rate(order):
    # The rate fits in double precision but its square overflows.
    A = sp.csc_array([[-1.e160, 0.], [1.e160, 0.]])
    result = cram_solve(A, np.array([1., 0.]), 1., order=order)
    assert result == approx([0., 1.])


@pytest.mark.parametrize("order", [16, 48])
@pytest.mark.parametrize("substeps", [1, 3])
def test_cram_cyclic_chain(order, substeps):
    # Eliminating the first state introduces a coupling from state 3 to 2.
    A = np.array([[-1., 0., 3.], [1., -2., 0.], [0., 2., -3.]])
    n0 = np.array([1., 0., 0.])
    result = cram_solve(sp.csc_array(A), n0, 1., substeps, order=order)
    np.testing.assert_allclose(result, expm(A) @ n0, rtol=1.e-12)


def test_cram_integer_duplicates():
    # The combined decay rate exceeds the range of int8.
    data = np.array([-100, -100], dtype=np.int8)
    A = sp.csc_array((data, [0, 0], [0, 2]), shape=(1, 1))
    assert cram_solve(A, np.ones(1), 0.005) == approx([np.exp(-1.)])
    np.testing.assert_array_equal(A.data, [-100, -100])
