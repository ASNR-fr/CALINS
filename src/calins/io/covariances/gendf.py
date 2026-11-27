"""GAIA/ENDF (GENDF) covariance file parser."""

import os
from pathlib import Path

import numpy as np
import pandas as pd

from ..._logging import log_exec
from ...datatypes import CovarianceData
from ...exceptions import EmptyParsingError, UserInputError

__all__ = [
    "format_gendf_to_dataframe",
]


@log_exec()
def format_gendf_to_dataframe(input_path: Path):
    """
    Function to parse the GAIA ENDF covariance matrix file and extract the covariance values into a DataFrame, that can be passes to other functions.

    Parameters
    ----------
    input_path : str
        [Required] Path to the input covariance matrix folder.

    Returns
    -------
    CovarianceData
        Named tuple ``(cov_dataf, e_bins, group_nb, header)``: DataFrame of the covariance blocks
        (column ``COV``; the rows with ``ISO_V = REAC_V = 0`` hold the cross sections), energy bins,
        number of energy groups and header (``None``).
    """
    reac_trad_gendf = {
        "2": "ELASTIC",
        "4": "INELASTIC",
        "16": "NXN",
        "18": "FISSION",
        "101": "CAPTURE",
        "102": "N,GAMMA",
        "452": "NU",
        "455": "NU_D",
    }
    reac_trad_gendf_inv = {val: key for key, val in reac_trad_gendf.items()}

    dikt_cov = {"ISO_H": [], "REAC_H": [], "ISO_V": [], "REAC_V": [], "COV": []}
    e_bins = []
    group_nb = None

    cov_root = os.path.join(input_path)

    if not os.path.isdir(cov_root):
        raise UserInputError(
            f"Path {cov_root} is not a folder. Select a folder containing .gendf files."
        )

    for file in os.listdir(cov_root):

        if not file.endswith(".gendf"):
            continue

        with open(os.path.join(cov_root, file)) as f:
            lines = f.readlines()

        iMAT = lines[2][66:70]  # file.split('_')[0][:-1]
        iMAT1 = iMAT

        iso_1_id = file.split("_")[0][:-1]
        iso_2_id = iso_1_id

        file_group_nb = int(lines[2].split()[2])
        if group_nb is not None and file_group_nb != group_nb:
            raise UserInputError(
                f"All GENDF files of {cov_root} must share the same energy group number ({file} has {file_group_nb} groups, previous files have {group_nb})."
            )
        group_nb = file_group_nb

        grep_data = False
        val_tot_nb, start_x_idx, start_y_idx = None, None, None
        vals = []
        i_line = 0

        # SEND : Section END, defined by  MT  =  0
        # FEND : File END, defined by     MF  =  0
        # MEND : Material END, defined by MAT =  0
        # TEND : Tape END, defined by     MAT = -1
        # Read until the Nth-3 line
        while i_line < (len(lines) - 4):
            i_line += 1
            line = lines[i_line]
            # splited_part = textwrap.wrap(line[:66], 6)
            # 1 number = 11 digits
            # read the 6 numbers, delete empties
            splited_part = [
                line[i * 11 : (i + 1) * 11].replace(" ", "") for i in range(6)
            ]
            splited_part = [x for x in splited_part[:] if x != ""]

            # read the second part of the line (MAT,MF,MT)
            infos_part = line[66:]

            iMAT, iMF, iMT, data_progress_id = (
                infos_part[:4],
                str(int(infos_part[4:6])),
                str(int(infos_part[6:9])),
                infos_part[9:14],
            )

            # If SEND, read next line
            if (iMAT, iMF) != ("0", "0") and iMT == "0":
                continue
            # If FEND, read next line
            if iMAT != "0" and (iMF, iMT) == ("0", "0"):
                continue

            # If reading info RECORD MF1 MT451
            if iMAT != "0" and iMF == "1" and iMT == "451":
                # First line does not interest us, read next one
                i_line += 1
                line = lines[i_line]
                LIST_MF1451 = [
                    line[i * 11 : (i + 1) * 11].replace(" ", "") for i in range(6)
                ]
                LIST_MF1451 = [x for x in LIST_MF1451[:] if x != ""]
                e_bins = []
                while len(e_bins) < int(LIST_MF1451[4]):
                    i_line += 1
                    line = lines[i_line]
                    energylist = [
                        line[i * 11 : (i + 1) * 11].replace(" ", "") for i in range(6)
                    ]
                    energylist = [x for x in energylist[:] if x != ""]
                    for energy in energylist:
                        e_bins.append(_parse_endf_float(energy))

                e_bins = np.flip(e_bins).tolist()

            # If reading cross sections MF3 MTxxx
            crossSectionLine = []
            if iMAT != "0" and iMF == "3" and iMT != "0":
                while len(crossSectionLine) < int(splited_part[4]):
                    i_line += 1
                    line = lines[i_line]
                    LIST_MF3 = [
                        line[i * 11 : (i + 1) * 11].replace(" ", "") for i in range(6)
                    ]
                    LIST_MF3 = [x for x in LIST_MF3[:] if x != ""]
                    for CrossSec_str in LIST_MF3:
                        crossSectionLine.append(_parse_endf_float(CrossSec_str))

                dikt_cov["ISO_H"].append(int(iMAT))
                dikt_cov["REAC_H"].append(int(iMT))
                dikt_cov["ISO_V"].append(0)
                dikt_cov["REAC_V"].append(0)
                dikt_cov["COV"].append(crossSectionLine)

            if (
                len(splited_part) > 4
                and splited_part[2] == "0"
                and splited_part[3] in reac_trad_gendf.keys()
                and splited_part[4] == "0"
                and iMT in reac_trad_gendf.keys()
            ):

                reac_2_id = splited_part[3]

                grep_data = True

                sub_mat = np.zeros((group_nb, group_nb))

                continue

            elif grep_data:

                if (val_tot_nb, start_x_idx, start_y_idx) == (None, None, None):

                    val_tot_nb = int(splited_part[2])
                    start_x_idx = int(splited_part[3]) - 1
                    start_y_idx = int(splited_part[5]) - 1
                    continue

                for val_str in splited_part:
                    vals.append(_parse_endf_float(val_str))

                if len(vals) == val_tot_nb:

                    sub_mat[start_y_idx][start_x_idx : start_x_idx + val_tot_nb] = vals
                    val_tot_nb, start_x_idx, start_y_idx = None, None, None

                    vals = []

                    next_line_split = lines[i_line + 1].split()
                    if len(next_line_split) < 3 or next_line_split[2] == "0":

                        if not sum(np.array(sub_mat[:]).flatten()) == 0.0:

                            # Reverse energy bining order ->  decreasing from left to right
                            sub_mat = np.flip(sub_mat)

                            dikt_cov["ISO_H"].append(int(iso_1_id))
                            dikt_cov["REAC_H"].append(int(iMT))
                            dikt_cov["ISO_V"].append(int(iso_2_id))
                            dikt_cov["REAC_V"].append(int(reac_2_id))
                            dikt_cov["COV"].append(sub_mat.tolist())

                        grep_data = False

                    continue

    cov_df = pd.DataFrame(dikt_cov)

    if cov_df.empty:
        raise EmptyParsingError(
            f"No data was extracted from your var-covar matrix file : {input_path}"
        )

    return CovarianceData(cov_df, e_bins, group_nb, None)


def _parse_endf_float(s):
    """Parse an ENDF-6 formatted float string (e.g. '1.234567-3' -> 1.234567e-3)."""
    s = s.strip()
    if not s:
        return 0.0
    # ENDF shorthand: '1.234567+3' means 1.234567e+3, '1.234567-3' means 1.234567e-3
    # Check for sign in the exponent part (positions after the mantissa)
    if "E" in s.upper():
        return float(s)
    # Look for +/- sign that is NOT at position 0 (which would be a negative mantissa)
    for i in range(len(s) - 1, 0, -1):
        if s[i] in "+-" and s[i - 1] not in "eE":
            return float(s[:i] + "E" + s[i:])
    return float(s)
