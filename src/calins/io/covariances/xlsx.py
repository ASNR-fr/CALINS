"""Re-import of covariance data exported with ``NDCovariances.write_xlsx``."""

import ast
import os

import numpy as np
import pandas as pd

from ...datatypes import CovarianceData
from ...exceptions import EmptyParsingError, UserInputError

__all__ = [
    "E_BINS_SHEET",
    "format_xlsx_to_dataframe",
    "write_covariances_xlsx",
]

#: Name of the sheet holding the energy bins in the files written by ``write_xlsx``.
E_BINS_SHEET = "E_BINS"
COV_SHEET = "COV"


def write_covariances_xlsx(output_path, cov_dataf, e_bins):
    """Write the covariance blocks (sheet ``COV``) and the energy bins (sheet ``E_BINS``)."""
    # numpy blocks are written as lists, to be re-readable by format_xlsx_to_dataframe
    cov_dataf = cov_dataf.assign(
        COV=[
            value.tolist() if isinstance(value, np.ndarray) else value
            for value in cov_dataf["COV"]
        ]
    )
    with pd.ExcelWriter(output_path) as writer:
        cov_dataf.to_excel(writer, sheet_name=COV_SHEET)
        pd.DataFrame({"E_BINS": list(e_bins)}).to_excel(writer, sheet_name=E_BINS_SHEET)


def format_xlsx_to_dataframe(input_path: str):
    """
    Read an Excel file written by ``NDCovariances.write_xlsx``.

    The covariance blocks are read from the first sheet and the energy bins from the ``E_BINS``
    sheet. Files written by CALINS < 1.0 (column ``STD`` and energy bins stored in a pseudo-row
    ``ISO_H = REAC_H = ISO_V = REAC_V = 0``) are still supported.

    Parameters
    ----------
    input_path : str
        [Required] Path to the xlsx file.

    Returns
    -------
    CovarianceData
        Named tuple ``(cov_dataf, e_bins, group_nb, header)`` (``header`` is ``None``).
    """
    if not os.path.isfile(input_path):
        raise UserInputError(
            f"Path {input_path} is not a file. Select a valid covariance matrix xlsx file."
        )

    sheets = pd.read_excel(input_path, sheet_name=None, index_col=0)
    cov_df = next(iter(sheets.values()))

    if "COV" not in cov_df.columns and "STD" in cov_df.columns:
        cov_df = cov_df.rename(columns={"STD": "COV"})

    # Convert string representations of lists back to actual lists of floats
    cov_df["COV"] = cov_df["COV"].apply(
        lambda x: ast.literal_eval(x) if isinstance(x, str) else x
    )

    e_bins = []
    legacy_e_bins_row = (
        (cov_df["ISO_H"] == 0)
        & (cov_df["REAC_H"] == 0)
        & (cov_df["ISO_V"] == 0)
        & (cov_df["REAC_V"] == 0)
    )
    if legacy_e_bins_row.any():
        e_bins = list(cov_df.loc[legacy_e_bins_row, "COV"].iloc[0])
        cov_df = cov_df[~legacy_e_bins_row].reset_index(drop=True)
    if E_BINS_SHEET in sheets:
        e_bins = sheets[E_BINS_SHEET]["E_BINS"].dropna().astype(float).tolist()

    # group_nb from the last covariance block (2D list)
    for value in reversed(cov_df["COV"].to_list()):
        if isinstance(value, list) and len(value) > 0 and isinstance(value[0], list):
            group_nb = len(value)
            break
    else:
        raise EmptyParsingError(
            "Cannot determine group_nb from covariance dataframe, seems like the covariance dataframe does not include 2D lists."
        )

    return CovarianceData(cov_df, e_bins, group_nb, None)
