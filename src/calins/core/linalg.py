"""Linear algebra helpers for symmetric positive-definite (SPD) matrices."""

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from .._logging import write_and_print
from ..exceptions import CalinsError

__all__ = ["spd_factor", "spd_solve", "inv_spd"]

_NOT_SPD_MSG = (
    "The covariance data you chose lead to a non-invertible (or non positive-definite) matrix. "
    "The assimilation process is not possible."
)


def spd_factor(mat):
    """Cholesky factorisation of a SPD matrix (to be used with :func:`spd_solve`).

    Raises
    ------
    CalinsError
        If the matrix is not positive-definite.
    """
    try:
        return cho_factor(np.asarray(mat, dtype=float), lower=True, check_finite=True)
    except (np.linalg.LinAlgError, ValueError) as e:
        write_and_print(f"ERROR : {_NOT_SPD_MSG}")
        raise CalinsError(_NOT_SPD_MSG) from e


def spd_solve(factor, b):
    """Solve ``A x = b`` from the factorisation returned by :func:`spd_factor`."""
    return cho_solve(factor, b, check_finite=False)


def inv_spd(mat):
    """Inverse of a SPD matrix through its Cholesky factorisation (symmetric result)."""
    factor = spd_factor(mat)
    inv = spd_solve(factor, np.eye(factor[0].shape[0]))
    return 0.5 * (inv + inv.T)
