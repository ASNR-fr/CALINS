"""COMAC (CEA) covariance folder parser."""

import os
import re

import numpy as np
import pandas as pd

from ..._logging import log_exec, warn
from ...constants import iso_z
from ...datatypes import CovarianceData
from ...exceptions import EmptyParsingError, UserInputError

__all__ = [
    "format_comac_to_dataframe",
]


# ------------------------------------------------


@log_exec()
def format_comac_to_dataframe(input_path: str):
    """
    Function to parse the COMAC (CEA) covariance matrix folder and extract the covariance values into a DataFrame, that can be passes to other functions.

    Parameters
    ----------
    input_path : str
        [Required] Path to the input covariance matrix folder.

    Returns
    -------
    CovarianceData
        Named tuple ``(cov_dataf, e_bins, group_nb, header)``: DataFrame of the covariance blocks
        (column ``COV``), energy bins (``[]``, not stored in COMAC files), number of energy groups
        and header (``None``).
    """

    reac_trad_comac = {
        "2": "ELASTIC",
        "4": "INELASTIC",
        "16": "NXN",
        "18": "FISSION",
        "101": "CAPTURE",
        "452": "NU",
        "455": "NU_D",
    }
    reac_trad_comac_inv = {val: key for key, val in reac_trad_comac.items()}

    dikt_cov = {"ISO_H": [], "REAC_H": [], "ISO_V": [], "REAC_V": [], "COV": []}

    cov_root = os.path.join(input_path)

    if not os.path.isdir(cov_root):
        raise UserInputError(
            f"Path {cov_root} is not a folder. Select a folder containing COMAC files."
        )

    for file in os.listdir(cov_root):

        if not os.path.isfile(os.path.join(cov_root, file)):
            continue

        if not 'cov' in file.lower():
            warn(f"File {file} is not a COMAC covariance file - it is ignored.")
            continue

        if '.' in file:
            warn(f"File {file} has an extension - it is ignored.")
            continue

        with open(os.path.join(cov_root, file)) as f:
            lines = f.readlines()

        if len(lines) < 2:
            warn(f"COMAC file {file} is empty or truncated - it is ignored.")
            continue

        group_nb = len(lines[1].split())  # ! Important assumption !

        for i_line, line in enumerate(lines):

            line_parts = line.split()

            if len(line_parts) < 3:
                continue

            if (
                line_parts[0] in reac_trad_comac_inv
                and line_parts[2] in reac_trad_comac_inv
            ):
                dikt_cov["REAC_V"].append(int(reac_trad_comac_inv[line_parts[0]]))
                dikt_cov["REAC_H"].append(int(reac_trad_comac_inv[line_parts[2]]))

                try:
                    for idx, direction in enumerate(["V", "H"], start=1):
                        Z = re.findall("[A-Z]+", line_parts[idx * 2 - 1].upper())
                        A = re.findall("[0-9]+", line_parts[idx * 2 - 1])

                        if len(A) != 0:
                            iso_idx = iso_z[Z[0]] * 1000 + int(A[0])
                        else:
                            iso_idx = iso_z[Z[0]] * 1000

                        dikt_cov[f"ISO_{direction}"].append(iso_idx)

                except:
                    warn(f"Isotopes in line '{line}' could not be identified")
                    if len(dikt_cov["ISO_V"]) == len(dikt_cov["ISO_H"]) + 1:
                        dikt_cov["ISO_V"].pop(-1)
                    dikt_cov["REAC_V"].pop()
                    dikt_cov["REAC_H"].pop()
                    continue

                stds_v = np.array([float(x) / 100 for x in lines[i_line + 1].split()])
                stds_h = np.array([float(x) / 100 for x in lines[i_line + 2].split()])

                corr_vals = np.array(
                    [
                        [float(val) for val in x.split()]
                        for x in lines[i_line + 3 : i_line + group_nb + 3]
                    ]
                )

                # cov_ij = corr_ij * std_v_i * std_h_j
                cov_vals = np.round(corr_vals * np.outer(stds_v, stds_h), 13)

                dikt_cov["COV"].append(cov_vals.tolist())

    cov_df = pd.DataFrame(dikt_cov)

    if cov_df.empty:
        raise EmptyParsingError(
            f"No data was extracted from your var-covar matrix file : {input_path}"
        )

    return CovarianceData(cov_df, [], group_nb, None)
