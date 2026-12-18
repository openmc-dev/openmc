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


def cram_solve(A, n0, dt, order=48, substeps=1):
    """Solve a single Bateman system using C++ CRAM.

    Parameters
    ----------
    A : scipy.sparse array or matrix
        Square transmutation matrix. Converted to CSC format for the solve.
    n0 : numpy.ndarray
        Initial atom number vector.
    dt : float
        Time step in seconds.
    order : int
        CRAM approximation order (16 or 48).
    substeps : int
        Number of equal substeps to use within ``dt``.

    Returns
    -------
    numpy.ndarray
        Final atom numbers.

    """
    cv.check_type("order", order, numbers.Integral)
    if order not in (16, 48):
        raise ValueError(f"CRAM order must be 16 or 48, got {order}")
    cv.check_type("substeps", substeps, numbers.Integral)
    cv.check_greater_than("substeps", substeps, 0)
    int_max = np.iinfo(np.int32).max
    cv.check_less_than("substeps", substeps, int_max, equality=True)

    A = csc_array(A, dtype=np.float64)
    n = A.shape[0]
    if A.shape != (n, n):
        raise ValueError(f"A must be square, got shape {A.shape}")
    n0 = np.asarray(n0, dtype=np.float64)
    if n0.shape != (n,):
        raise ValueError(f"n0 must have shape ({n},), got {n0.shape}")

    # Check buffers before narrowing indices to the C API's integer type.
    cv.check_less_than("matrix dimension", n, int_max)
    cv.check_less_than("nonzero count", A.nnz, int_max, equality=True)
    if np.any(A.indptr[1:] < A.indptr[:-1]):
        raise ValueError("Column pointers must be nondecreasing")
    A.check_format(full_check=True)
    if not A.has_canonical_format:
        # Sorting and summing duplicates modifies the sparse buffers in place.
        A = A.copy()
        A.sum_duplicates()

    n0 = np.ascontiguousarray(n0)
    indptr = np.ascontiguousarray(A.indptr, dtype=np.int32)
    indices = np.ascontiguousarray(A.indices, dtype=np.int32)
    data = np.ascontiguousarray(A.data, dtype=np.float64)
    result = np.empty(n, dtype=np.float64)

    _dll.openmc_cram_solve(
        n, indptr, indices, data, n0, float(dt), order, int(substeps), result)

    return result
