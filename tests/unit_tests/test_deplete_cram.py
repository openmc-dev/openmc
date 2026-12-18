"""Tests for cram.py.

Compares a few Mathematica matrix exponentials to CRAM16/CRAM48.
Tests substep accuracy against self-converged reference solutions.
"""

import numpy as np
import pytest
import scipy.sparse as sp
from pytest import approx
from scipy.linalg import expm

from openmc.deplete.cram import CRAM16, CRAM48
from openmc.exceptions import InvalidArgumentError
from openmc.lib.deplete import cram_solve


def test_CRAM16():
    """Test 16th order CRAM against Mathematica reference."""
    x = np.array([1.0, 1.0])
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    dt = 0.1

    z = CRAM16(mat, x, dt)

    z0 = np.array((0.904837418035960, 0.576799023327476))

    assert z == approx(z0)


def test_CRAM48():
    """Test 48th order CRAM against Mathematica reference."""
    x = np.array([1.0, 1.0])
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    dt = 0.1

    z = CRAM48(mat, x, dt)

    z0 = np.array((0.904837418035960, 0.576799023327476))

    assert z == approx(z0)


def test_cram_solve_cpp():
    """Test C++ cram_solve binding directly against Mathematica reference."""
    A = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    n0 = np.array([1.0, 1.0])
    dt = 0.1

    z48 = cram_solve(A, n0, dt, order=48)
    z16 = cram_solve(A, n0, dt, order=16)

    z_ref = np.array((0.904837418035960, 0.576799023327476))

    assert z48 == approx(z_ref)
    assert z16 == approx(z_ref)


def test_substeps1_matches_original():
    """substeps=1 must be bitwise identical to original result."""
    x = np.array([1.0, 1.0])
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    dt = 0.1

    z_orig = CRAM48(mat, x, dt)
    z_sub1 = CRAM48(mat, x, dt, substeps=1)
    z_cpp = cram_solve(mat, x, dt, order=48, substeps=1)

    np.testing.assert_array_equal(z_sub1, z_orig)
    np.testing.assert_array_equal(z_cpp, z_orig)


def test_substeps2_matches_two_half_steps():
    """substeps=2 must match two independent CRAM calls with dt/2."""
    x = np.array([1.0, 1.0])
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])
    dt = 1.0

    z_half = CRAM48(mat, x, dt / 2)
    z_two = CRAM48(mat, z_half, dt / 2)
    z_sub2 = CRAM48(mat, x, dt, substeps=2)
    z_cpp = cram_solve(mat, x, dt, order=48, substeps=2)

    assert z_sub2 == approx(z_two, rel=1e-12)
    assert z_cpp == approx(z_two, rel=1e-12)


@pytest.mark.parametrize("substeps", [0, -1])
def test_invalid_substeps(substeps):
    """substeps must be a positive integer at call time."""
    x = np.array([1.0, 1.0])
    mat = sp.csc_array([[-1.0, 0.0], [-2.0, -3.0]])

    with pytest.raises(ValueError, match="substeps"):
        CRAM48(mat, x, 0.1, substeps=substeps)

    with pytest.raises(ValueError, match="substeps"):
        cram_solve(mat, x, 0.1, order=48, substeps=substeps)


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

    n_ref = CRAM16(mat, x, dt, substeps=128)

    prev_err = np.inf
    for substeps in [1, 2, 4, 8, 16]:
        n_sub = CRAM16(mat, x, dt, substeps=substeps)
        err = np.linalg.norm(n_sub - n_ref) / np.linalg.norm(n_ref)
        assert err < prev_err
        prev_err = err


@pytest.mark.parametrize("solve", [CRAM48, cram_solve])
def test_cram_dimensions(solve):
    for shape in [(2, 1), (2, 3)]:
        with pytest.raises(ValueError, match="square"):
            solve(sp.csc_array(shape), np.ones(2), 1.0)

    for shape in [(1,), (3,), (2, 1)]:
        with pytest.raises(ValueError, match="n0"):
            solve(sp.csc_array((2, 2)), np.ones(shape), 1.0)


def test_cram_invalid_buffers():
    A = sp.csc_array([[-1.0]])
    A.data = np.empty(0)
    with pytest.raises(ValueError):
        cram_solve(A, np.ones(1), 1.0)

    A = sp.csc_array((2, 2))
    A.indptr[1] = 1
    with pytest.raises(ValueError, match="nondecreasing"):
        cram_solve(A, np.ones(2), 1.0)

    A = sp.csc_array([[-1.0]])
    A.indices[0] = 1
    with pytest.raises(InvalidArgumentError, match="row index"):
        cram_solve(A, np.ones(1), 1.0)


@pytest.mark.parametrize("solve", [CRAM16, CRAM48, cram_solve])
def test_cram_input_layout(solve):
    # One parent decays into a stable daughter. Split the production rate
    # between two unsorted entries and use a strided initial composition.
    A = sp.csc_array(([0.5, -1., 0.5], [1, 0, 1], [0, 3, 3]), shape=(2, 2))
    n0 = np.array([1., 2., 0.])[::2]
    expected = [np.exp(-1.), 1. - np.exp(-1.)]
    assert solve(A, n0, 1.) == approx(expected)
    np.testing.assert_array_equal(A.indices, [1, 0, 1])
    np.testing.assert_array_equal(A.data, [0.5, -1., 0.5])
    assert solve(A.tocsr(), n0, 1.) == approx(expected)


@pytest.mark.parametrize("solve", [CRAM16, CRAM48])
def test_cram_large_decay_rate(solve):
    # The rate fits in double precision but its square overflows.
    A = sp.csc_array([[-1.e160, 0.], [1.e160, 0.]])
    assert solve(A, np.array([1., 0.]), 1.) == approx([0., 1.])


@pytest.mark.parametrize("solve", [CRAM16, CRAM48])
@pytest.mark.parametrize("substeps", [1, 3])
def test_cram_cyclic_chain(solve, substeps):
    # Eliminating the first state introduces a coupling from state 3 to 2.
    A = np.array([[-1., 0., 3.], [1., -2., 0.], [0., 2., -3.]])
    n0 = np.array([1., 0., 0.])
    result = solve(sp.csc_array(A), n0, 1., substeps=substeps)
    np.testing.assert_allclose(result, expm(A) @ n0, rtol=1.e-12)


def test_cram_integer_duplicates():
    # The combined decay rate exceeds the range of int8.
    data = np.array([-100, -100], dtype=np.int8)
    A = sp.csc_array((data, [0, 0], [0, 2]), shape=(1, 1))
    assert cram_solve(A, np.ones(1), 0.005) == approx([np.exp(-1.)])
    np.testing.assert_array_equal(A.data, [-100, -100])
