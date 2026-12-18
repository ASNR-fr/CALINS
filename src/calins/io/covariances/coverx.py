"""SCALE COVERX covariance parsers (binary and text) and SCALE correlation text parser."""

import os
import re
from math import ceil

import numpy as np
import pandas as pd

from ..._logging import log_exec, warn
from ...constants import reac_trad
from ...datatypes import CovarianceData
from ...exceptions import EmptyParsingError, UserInputError

__all__ = [
    "format_scale_corr_to_dataframe",
    "format_scale_binary_to_dataframe",
    "format_scale_txt_to_dataframe",
]


@log_exec()
def format_scale_corr_to_dataframe(input_path: str, output_path: str = None):
    """
    UNMAINTAINED/UNUSED : Function to parse the SCALE correlation matrix text file and extract the correlation values into a DataFrame, that can be passes to other functions.

    Parameters
    ----------
    input_path : str
        [Required] Path to the input correlation matrix text file.
    output_path : str, optional
        Path to store the DataFrame as an Excel file. The default is None.

    Returns
    -------
    pd.DataFrame
        DataFrame containing the correlation values. This DataFrame can be passed to other functions.
    """
    corr_root = os.path.join(input_path)

    with open(corr_root) as f:
        lines_corr = f.readlines()

    dikt_corr = {"ISO_H": [], "REAC_H": [], "ISO_V": [], "REAC_V": [], "CORR": []}

    group_nb = int(lines_corr[1].split()[1])

    corr_vals_block_len = ceil(group_nb**2 / 6)
    iso_reac_block_dist = ceil((group_nb + 1) / 6) + 1

    for i, line in enumerate(lines_corr):
        if line.startswith(" 9d") and i != 1:
            iso_reac_line = lines_corr[i - iso_reac_block_dist]
            if iso_reac_line.split()[2] not in ["1", "101"] and iso_reac_line.split()[
                4
            ] not in ["1", "101"]:
                dikt_corr["ISO_H"].append(int(iso_reac_line.split()[1]))
                dikt_corr["REAC_H"].append(int(iso_reac_line.split()[2]))
                dikt_corr["ISO_V"].append(int(iso_reac_line.split()[3]))
                dikt_corr["REAC_V"].append(int(iso_reac_line.split()[4]))

                corr_val = [
                    float(x)
                    for x in "".join(lines_corr[i : i + corr_vals_block_len]).split()[
                        1:
                    ]
                ]
                corr_val = np.reshape(corr_val, ((group_nb, group_nb)))
                dikt_corr["CORR"].append(corr_val.tolist())

    corr_df = pd.DataFrame(dikt_corr)

    if corr_df.empty:
        raise EmptyParsingError(
            f"No data was extracted from your correlation matrix file : {input_path}"
        )

    if output_path != None:
        if output_path.endswith(".xlsx"):
            corr_df.to_excel(output_path)
        elif os.path.isdir(output_path):
            corr_df.to_excel(os.path.join(output_path, "CORR_MAT_SCALE.xlsx"))
        else:
            corr_df.to_excel(output_path + ".xlsx")

    return corr_df


@log_exec()
def format_scale_binary_to_dataframe(input_path: str, big_endian=False):
    """
    Function to parse the SCALE covariance matrix binary file and extract the covariance values into a DataFrame, that can be passes to other functions.

    Parameters
    ----------
    input_path : str
        [Required] Path to the input covariance matrix binary file.
    big_endian : bool, optional
        Indicates if the binary file has integers and floats in big-endian format. Can be usefull for old COVERX files. The default is False.

    Returns
    -------
    CovarianceData
        Named tuple ``(cov_dataf, e_bins, group_nb, header)``: DataFrame of the covariance blocks
        (column ``COV``), energy bins, number of energy groups and header of the file.
    """
    with open(input_path, "rb") as input_file:
        reader = _BinaryReader(input_file.read(), ">" if big_endian else "=")

    dikt_cov = {"ISO_H": [], "REAC_H": [], "ISO_V": [], "REAC_V": [], "COV": []}

    reader.skip(1)

    # Read the file identification
    hname = reader.text(_WORD)
    huse = reader.text(2 * _WORD)
    ivers = int(reader.ints(1)[0])
    reader.skip(2)

    # Read the file control
    ngroup, nngrup, nggrup, ntype, nmmp, nmtrix, nholl = (
        int(x) for x in reader.ints(7)
    )
    reader.skip(2)

    # Read the file description
    desc = reader.text(nholl * _WORD)
    reader.skip(2)

    header = f"{hname} {huse} {ivers} {desc}\n"
    header += f"{ngroup: >12}{ntype: >12}{nmtrix: >12}{nmmp: >12}\n"

    # Read the neutron group boundaries
    e_bins = reader.floats(nngrup + 1).tolist()
    reader.skip(2)

    # Material-reaction control, then cross sections and errors (not used)
    reader.ints(3 * nmmp)
    for _ in range(nmmp):
        reader.skip(2)
        reader.floats(2 * ngroup)

    # Read the matrices
    for _ in range(nmtrix):
        reader.skip(2)
        mat1, mt1, mat2, mt2, nblock = (int(x) for x in reader.ints(5))
        mat1 = _MAT_RENAMES.get(mat1, mat1)
        mat2 = _MAT_RENAMES.get(mat2, mat2)
        reader.skip(2)

        jband_ijj = reader.ints(2 * ngroup)
        jband, ijj = jband_ijj[0::2], jband_ijj[1::2]
        reader.ints(nblock)  # lgpr
        reader.skip(2)

        values = reader.floats(int(jband.sum()))
        cov = np.zeros((nngrup, nngrup))
        start = 0
        for j in range(ngroup):
            band = int(jband[j])
            first = 1 + j - int(ijj[j])
            cov[j, np.arange(first, first + band)] = values[start : start + band]
            start += band

        if np.sum(cov) == 0.0:
            continue

        dikt_cov["ISO_H"].append(mat1)
        dikt_cov["REAC_H"].append(mt1)
        dikt_cov["ISO_V"].append(mat2)
        dikt_cov["REAC_V"].append(mt2)
        dikt_cov["COV"].append(cov.tolist())

    cov_df = pd.DataFrame(dikt_cov)

    if cov_df.empty:
        raise EmptyParsingError(
            f"No data was extracted from your var-covar matrix file : {input_path}"
        )

    return CovarianceData(cov_df, e_bins, ngroup, header)


_WORD = 6  # Byte-size of the COVERX words
_MAT_RENAMES = {1801: 8001001, 1802: 8001002}


class _BinaryReader:
    """Sequential reader of 4-byte integers/floats and ASCII words in a COVERX buffer."""

    def __init__(self, data, byte_order):
        self.data = data
        self.pos = 0
        self.int_dtype = np.dtype(f"{byte_order}i4")
        self.float_dtype = np.dtype(f"{byte_order}f4")

    def skip(self, numbers):
        """Skip ``numbers`` 4-byte values (Fortran record markers)."""
        self.pos += 4 * numbers

    def text(self, size):
        value = self.data[self.pos : self.pos + size].decode("ascii")
        self.pos += size
        return value

    def _read(self, dtype, count):
        values = np.frombuffer(self.data, dtype=dtype, count=count, offset=self.pos)
        self.pos += 4 * count
        return values

    def ints(self, count):
        return self._read(self.int_dtype, count)

    def floats(self, count):
        return self._read(self.float_dtype, count)


@log_exec()
def format_scale_txt_to_dataframe(input_path: str):
    """
    Function to parse the SCALE covariance matrix text file and extract the covariance values into a DataFrame, that can be passes to other functions.

    Parameters
    ----------
    input_path : str
        [Required] Path to the input covariance matrix text file.

    Returns
    -------
    CovarianceData
        Named tuple ``(cov_dataf, e_bins, group_nb, header)``: DataFrame of the covariance blocks
        (column ``COV``), energy bins, number of energy groups and header of the file.
    """
    cov_root = os.path.join(input_path)

    if not os.path.isfile(cov_root):
        raise UserInputError(
            f"Path {cov_root} is not a file. Select a valid covariance matrix text file."
        )

    with open(cov_root) as f:
        lines_cov = f.readlines()

    dikt_cov = {"ISO_H": [], "REAC_H": [], "ISO_V": [], "REAC_V": [], "COV": []}

    group_nb = int(lines_cov[1].split()[0])

    header = " ".join(lines_cov[0:2])

    e_bins = [
        float(e_bin)
        for e_bin in " ".join(lines_cov[2 : 2 + ceil((group_nb + 1) / 5)]).split()
    ]

    # reaction ID -> isotopes, for the reactions not registered in reac_trad (ignored)
    unregistered_reacs = {}

    for i, line in enumerate(lines_cov):

        line_split = line.split()
        # Block header: "ISO_H REAC_H ISO_V REAC_V 1" (integers, isotopes > 0)
        if (
            i > 2
            and len(line_split) == 5
            and all(re.fullmatch(r"-?\d+", value) for value in line_split)
            and int(line_split[0]) > 0
            and int(line_split[2]) > 0
        ):
            if line_split[1] == "1" or line_split[3] == "1":
                continue
            not_registered = [
                (iso, reac)
                for iso, reac in (line_split[0:2], line_split[2:4])
                if reac not in reac_trad
            ]
            if not_registered:
                for iso, reac in not_registered:
                    unregistered_reacs.setdefault(reac, set()).add(iso)
                continue

            dikt_cov["ISO_H"].append(int(line_split[0]))
            dikt_cov["REAC_H"].append(int(line_split[1]))
            dikt_cov["ISO_V"].append(int(line_split[2]))
            dikt_cov["REAC_V"].append(int(line_split[3]))

            cov_val = []
            j = 0
            while len(cov_val) < group_nb * group_nb:
                cov_val.extend(float(val) for val in lines_cov[i + 1 + j].split())
                j += 1

            dikt_cov["COV"].append(np.reshape(cov_val, (group_nb, group_nb)).tolist())

    if unregistered_reacs:
        details = "; ".join(
            f"{reac} ({', '.join(sorted(isos, key=int))})"
            for reac, isos in sorted(
                unregistered_reacs.items(), key=lambda x: int(x[0])
            )
        )
        warn(
            f"The following reaction IDs of the file {input_path} are not registered in calins.reac_trad and their covariances are ignored: {details}. Register them with calins.register_reaction(reac_id, name) before reading the file to take them into account.",
            bypass_verbose=True,
        )

    cov_df = pd.DataFrame(dikt_cov)

    if cov_df.empty:
        raise EmptyParsingError(
            f"No data was extracted from your var-covar matrix file : {input_path}"
        )

    return CovarianceData(cov_df, e_bins, group_nb, header)
