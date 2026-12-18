"""Ctypes bindings for C++ depletion solvers."""

from ctypes import c_int, c_double
import numbers

import numpy as np
from numpy.ctypeslib import ndpointer

import openmc.checkvalue as cv
from .._sparse_compat import csc_array
from .error import _error_handler
from . import _dll

_array_1d_int = ndpointer(dtype=np.int32, ndim=1, flags='CONTIGUOUS')
_array_1d_dbl = ndpointer(dtype=np.float64, ndim=1, flags='CONTIGUOUS')

# --- CRAM single-material solve ---

_dll.openmc_cram_solve.restype = c_int
_dll.openmc_cram_solve.errcheck = _error_handler
_dll.openmc_cram_solve.argtypes = [
    c_int,          # n
    _array_1d_int,  # indptr
    _array_1d_int,  # indices
    _array_1d_dbl,  # data
    _array_1d_dbl,  # n0
    c_double,       # dt
    c_int,          # order
    c_int,          # substeps
    _array_1d_dbl,  # result
]


def cram_solve(A, n0, dt, substeps=1, *, order=48):
    """Solve the Bateman equations using IPF CRAM.

    Implements the Incomplete Partial Fraction form of the Chebyshev
    Rational Approximation Method (CRAM) as described in M. Pusa,
    "`Higher-Order Chebyshev Rational Approximation Method and Application to
    Burnup Equations <https://doi.org/10.13182/NSE15-26>`_," Nucl. Sci. Eng.,
    182:3, 297-318. When ``substeps > 1`` the time interval is split into
    equal sub-intervals and LU factorizations are reused across them as
    described in A. Isotalo and M. Pusa, "`Improving the Accuracy of the
    Chebyshev Rational Approximation Method Using Substeps
    <https://doi.org/10.13182/NSE15-67>`_," Nucl. Sci. Eng., 183:1, 65-77.

    Parameters
    ----------
    A : scipy.sparse array or matrix
        Square transmutation matrix. Entry ``A[j, i]`` gives the rate at which
        nuclide ``i`` transmutes to nuclide ``j``.
    n0 : numpy.ndarray
        Initial atom numbers or number densities.
    dt : float
        Time interval in seconds.
    substeps : int, optional
        Number of equal substeps within ``dt``. Defaults to 1.
    order : {16, 48}, optional
        CRAM approximation order. Defaults to 48.

    Returns
    -------
    numpy.ndarray
        Final composition in the same units as ``n0``.

    """
    if order not in (16, 48):
        raise ValueError(f"CRAM order must be 16 or 48, got {order}")
    cv.check_type("substeps", substeps, numbers.Integral)
    cv.check_greater_than("substeps", substeps, 0)

    if not isinstance(A, csc_array):
        A = csc_array(A)
    n = A.shape[0]
    if A.shape != (n, n):
        raise ValueError(f"A must be square, got shape {A.shape}")
    n0 = np.asarray(n0, dtype=np.float64)
    if n0.shape != (n,):
        raise ValueError(f"n0 must have shape ({n},), got {n0.shape}")

    if not A.has_canonical_format:
        # Sorting and summing duplicates modifies the sparse buffers in place.
        A = A.astype(np.float64, copy=True)
        A.sum_duplicates()

    n0 = np.ascontiguousarray(n0)
    indptr = np.ascontiguousarray(A.indptr, dtype=np.int32)
    indices = np.ascontiguousarray(A.indices, dtype=np.int32)
    data = np.ascontiguousarray(A.data, dtype=np.float64)
    result = np.empty(n, dtype=np.float64)

    _dll.openmc_cram_solve(
        n, indptr, indices, data, n0, float(dt), order, int(substeps), result)

    return result
