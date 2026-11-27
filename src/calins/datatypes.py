"""Data model of CALINS: typed containers returned by the parsers and the analyses.

The result containers are ``dict`` / ``tuple`` subclasses, so that the code written for the
former plain-dict / tuple returns keeps working
(``result["total_value"]``, ``cov_df, e_bins, group_nb, header = read_covariances(...)``).
"""

from dataclasses import dataclass
from typing import List, NamedTuple, Optional

import pandas as pd

__all__ = ["CovarianceData", "SensitivityData", "SimilarityResult", "USLResult"]


class CovarianceData(NamedTuple):
    """Output of the covariance parsers.

    ``cov_dataf`` has the columns ``ISO_H``, ``REAC_H``, ``ISO_V``, ``REAC_V`` and ``COV``
    (one ``group_nb x group_nb`` relative covariance block per row, as a list of lists).
    ``e_bins`` are the energy bin boundaries (descending, eV), ``header`` the textual header
    of the file when available.
    """

    cov_dataf: pd.DataFrame
    e_bins: List[float]
    group_nb: int
    header: Optional[str] = None


@dataclass
class SensitivityData:
    """Content of a SDF file, read in a single pass (see :func:`calins.read_sdf`).

    ``resp_calc``/``sigma_resp_calc`` and ``resp_expe``/``sigma_resp_expe`` are ``None``
    when they are not present in the file.
    """

    sensitivities: pd.DataFrame
    group_nb: int
    e_bins: List[float]
    resp_calc: Optional[float] = None
    sigma_resp_calc: Optional[float] = None
    resp_expe: Optional[float] = None
    sigma_resp_expe: Optional[float] = None


class _AttrDict(dict):
    """``dict`` whose keys are also readable as attributes (``result.USL``)."""

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError:
            raise AttributeError(
                f"'{type(self).__name__}' object has no attribute or key '{name}'"
            ) from None


class SimilarityResult(_AttrDict):
    """Detailed result of a similarity index (when ``return_iso_reac_list`` / ``return_partial``
    / ``return_decomposition`` is requested).

    ``dict`` holding ``total_value`` and the requested details among ``iso_reac_list``,
    ``partial`` and ``decomposition``; the keys are also readable as attributes.
    """

    def __init__(
        self, total_value, iso_reac_list=None, partial=None, decomposition=None
    ):
        super().__init__(total_value=total_value)
        for key, value in (
            ("iso_reac_list", iso_reac_list),
            ("partial", partial),
            ("decomposition", decomposition),
        ):
            if value is not None:
                self[key] = value

    def __float__(self):
        return float(self["total_value"])


class USLResult(_AttrDict):
    """Result of a USL validation method (``Assimilation.USL_gllsm``, ``USL_parametric``, ...).

    ``dict`` of the values of the method (``result["USL"]``), also readable as attributes
    (``result.USL``). ``method`` is the name of the validation method.
    """

    def __init__(self, method, values=None):
        super().__init__(values or {})
        self.method = method

    def __repr__(self):
        return f"USLResult(method={self.method!r}, values={dict.__repr__(self)})"
