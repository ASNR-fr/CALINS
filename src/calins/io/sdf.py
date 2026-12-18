"""SDF (TSUNAMI-A/B, MCNP) sensitivity file parser and energy condensation."""

import os
import re
from math import ceil, sqrt
from typing import NamedTuple

import numpy as np
import pandas as pd

from .._logging import log_exec, warn
from ..constants import reac_trad
from ..datatypes import SensitivityData
from ..exceptions import EmptyParsingError, UserInputError

__all__ = [
    "read_sdf",
    "condense_binning",
    "condense_sdf",
    "format_sensi_to_dataframe",
]


# --------------------------------------------------------------------------------------
# Low-level helpers shared by the parser and the condensation
# --------------------------------------------------------------------------------------


def _read_lines(input_sdf_path):
    if not os.path.isfile(input_sdf_path):
        raise UserInputError(
            f"Path {input_sdf_path} is not a file. Select a valid SDF file."
        )
    with open(input_sdf_path) as f:
        return f.readlines()


class _Layout(NamedTuple):
    """Block layout of a SDF file (TSUNAMI-A: no group-wise std, TSUNAMI-B: with std)."""

    formatting: str
    headers_length: int
    headers_line_nb: int
    block_length: int

    @property
    def has_std_block(self):
        return self.formatting == "TSUNAMI-B"


def _detect_layout(lines_sensi, group_nb):
    if lines_sensi[3].split()[1] == "+/-":
        return _Layout("TSUNAMI-B", 4, 4, 4 - 1 + ceil(group_nb / 5) * 2)
    return _Layout("TSUNAMI-A", 6, 2, 2 - 1 + ceil(group_nb / 5))


def _is_block_header(lines_sensi, i, line_split, group_nb, layout):
    """True if line ``i`` is the header of an isotope-reaction sensitivity block."""
    if len(line_split) != layout.headers_length:
        return False

    try:
        only_zeros = sum(abs(float(char)) for char in line_split) == 0.0
    except ValueError:
        only_zeros = False

    if not (
        i > (4 + ceil((group_nb + 1) / 5))
        and i < len(lines_sensi) - layout.block_length
        and line_split[3].replace("-", "").isdigit()
        and not only_zeros
    ):
        return False

    if layout.formatting == "TSUNAMI-B":
        return (
            len(lines_sensi[i + 1].split()) == 2
            and len(lines_sensi[i + 2].split()) == 4
        )
    return len(lines_sensi[i + 1].split()) == 3


def _read_values(lines_sensi, start, nb_lines):
    return [float(x) for x in "".join(lines_sensi[start : start + nb_lines]).split()]


def _read_group_nb(lines_sensi, input_sdf_path):
    for i, line in enumerate(lines_sensi):
        if "number of neutron groups" in line:
            return int(line.split()[0])
        if i > 50:
            break
    raise EmptyParsingError(
        f'The energy groups number is not written before the first 50 lines of your sdf file - Check your sdf file : {os.path.basename(input_sdf_path)} - Has to be written before the sentence "number of neutron groups"'
    )


def _read_energy_bins(lines_sensi, group_nb, input_sdf_path):
    for i, line in enumerate(lines_sensi):
        if "energy boundaries" in line:
            e_bins = _read_values(lines_sensi, i + 1, ceil((group_nb + 1) / 5))
            # Check if energy bins are sorted in descending order
            if e_bins != sorted(e_bins, reverse=True):
                raise UserInputError(
                    f"The energy binning of the sdf file is not sorted in descending order (as requested by TSUNAMI format) - Check your sdf file : {os.path.basename(input_sdf_path)}"
                )
            return e_bins
        if i > 500:
            break
    raise EmptyParsingError(
        f"The energy bins are not written before the first 500 lines of your sdf file - Check your sdf file : {os.path.basename(input_sdf_path)}"
    )


def _read_resp_calc(lines_sensi):
    """Calculated response on line 4: ``[resp] +/- [sigma] ... from the forward case``.

    Returns ``(None, None)`` if absent or out of the [0, 2] range.
    """
    try:
        line_split = lines_sensi[3].split()
        if line_split[1] == "+/-":
            resp, sigma = float(line_split[0]), float(line_split[2])
        elif re.search(" from the forward case", lines_sensi[3]):
            resp, sigma = float(line_split[0]), 0
        else:
            return None, None
    except (IndexError, ValueError):
        return None, None
    return resp, sigma


def _read_resp_expe(lines_sensi):
    """Experimental response on line 1 (``... expe : [resp] +/- [sigma]``) or on line 4
    (5 or 10 values). Returns ``(None, None)`` if absent or out of the [0, 2] range.
    """
    try:
        if re.search(" expe :", lines_sensi[0]):
            resp = float(lines_sensi[0].split()[-3])
            sigma = float(lines_sensi[0].split()[-1])
        elif len(lines_sensi[3].split()) in [5, 10]:
            resp = float(lines_sensi[3].split()[3])
            sigma = float(lines_sensi[3].split()[4])
        else:
            return None, None
    except (IndexError, ValueError):
        return None, None
    return resp, sigma


def read_sdf(
    input_sdf_path: str,
    filter_min_ratio_sensi_abs=0.0,
    occurrences_rule="sum",
    mcnp=False,
    std=False,
):
    """
    Read a SDF file in a single pass: sensitivities, energy groups and responses.

    Parameters are the same as :func:`format_sensi_to_dataframe`.

    Returns
    -------
    SensitivityData
        ``sensitivities`` (DataFrame), ``group_nb``, ``e_bins``, ``resp_calc``, ``sigma_resp_calc``,
        ``resp_expe``, ``sigma_resp_expe`` (``None`` when not available in the file).
    """
    _check_occurrences_rule(occurrences_rule)
    lines_sensi = _read_lines(input_sdf_path)
    group_nb = _read_group_nb(lines_sensi, input_sdf_path)
    sensitivities = _parse_sensitivities(
        lines_sensi,
        input_sdf_path,
        group_nb,
        filter_min_ratio_sensi_abs=filter_min_ratio_sensi_abs,
        occurrences_rule=occurrences_rule,
        mcnp=mcnp,
        std=std,
    )
    resp_calc, sigma_resp_calc = _read_resp_calc(lines_sensi)
    resp_expe, sigma_resp_expe = _read_resp_expe(lines_sensi)
    return SensitivityData(
        sensitivities=sensitivities,
        group_nb=group_nb,
        e_bins=_read_energy_bins(lines_sensi, group_nb, input_sdf_path),
        resp_calc=resp_calc,
        sigma_resp_calc=sigma_resp_calc,
        resp_expe=resp_expe,
        sigma_resp_expe=sigma_resp_expe,
    )


def _get_boundaries_idx(i_ebins, o_ebins):
    """Return sorted output boundaries and their indices in an input binning."""
    sorted_input = sorted(i_ebins)
    sorted_input_reverse = sorted(i_ebins, reverse=True)
    if sorted_input == i_ebins:
        reverse_sort = False
    elif sorted_input_reverse == i_ebins:
        reverse_sort = True
    else:
        raise ValueError("The energy binning of the sdf file is not sorted")

    sorted_o_ebins = sorted(o_ebins, reverse=reverse_sort)

    def find_boundary_idx(o_ebin):
        try:
            return i_ebins.index(o_ebin)
        except ValueError:
            for i, ebin in enumerate(i_ebins):
                if abs(o_ebin - ebin) / o_ebin < 0.0001:
                    warn(
                        f"The output energy binning for condensation has a binning that is (<)0.01% different from input binning: input {ebin}, output {o_ebin}"
                    )
                    return i
            raise UserInputError(
                f"The two energy binings are not compatibles for compression\n\
                Output ebin {o_ebin} not in input ebins {i_ebins}"
            )

    boundaries_idx = [find_boundary_idx(o_ebin) for o_ebin in sorted_o_ebins]
    return sorted_o_ebins, boundaries_idx


def condense_binning(values, i_ebins=None, o_ebins=None, std=False, boundaries_idx=None):
    if boundaries_idx is None:
        if i_ebins is None or o_ebins is None:
            raise UserInputError(
                "condense_binning requires i_ebins and o_ebins, or boundaries_idx."
            )
        _, boundaries_idx = _get_boundaries_idx(i_ebins, o_ebins)

    output_values = [
        (
            sum(values[boundaries_idx[k] : boundaries_idx[k + 1]])
            if std == False
            else np.sqrt(
                sum(np.array(values[boundaries_idx[k] : boundaries_idx[k + 1]]) ** 2)
            )
        )
        for k in range(len(boundaries_idx) - 1)
    ]

    return output_values


@log_exec()
def condense_sdf(input_sdf_path: str, output_ebins: list, output_sdf_path: str):
    """
    Function to condense the SDF file from its energy binning to a wider compatible energy binning, and export it as a new SDF file.

    Parameters
    ----------
    input_sdf_path : str
        Path to the input SDF file.
    output_ebins : list
        List of energy bins for the output SDF file. Not necessarily sorted.
    output_sdf_path : str
        Path to write the new SDF file.
    """

    if not isinstance(output_sdf_path, (str, os.PathLike)):
        raise UserInputError(
            "output_sdf_path must be a valid path to write the condensed SDF file."
        )

    lines_sensi = _read_lines(input_sdf_path)
    lines_output = lines_sensi[:]

    group_nb = int(lines_sensi[1].split()[0])

    layout = _detect_layout(lines_sensi, group_nb)
    headers_line_nb = layout.headers_line_nb
    # Only the TSUNAMI-B format contains a group-wise standard deviation block
    has_std_block = layout.has_std_block

    energy_bins = _read_energy_bins(lines_sensi, group_nb, input_sdf_path)
    output_ebins, boundaries_idx = _get_boundaries_idx(energy_bins, output_ebins)

    ngroup = len(output_ebins) - 1
    lines_output[1] = f"{ngroup: >10} number of neutron groups\n"

    for i, line in enumerate(lines_sensi):
        if line.startswith("energy boundaries"):
            text = ""
            for idx, energy in enumerate(output_ebins):
                if idx > 0 and idx % 5 == 0:
                    text += "\n"
                text += f"{energy:.6E}".rjust(14)
            text += "\n"

            for idx in range(ceil((group_nb + 1) / 5)):
                if idx == 0:
                    lines_output[i + 1 + idx] = text
                else:
                    lines_output[i + 1 + idx] = ""
            break

    pass_line = 0

    for i, line in enumerate(lines_sensi):

        if pass_line != 0:
            pass_line -= 1
            continue

        line_split = line.split()

        if _is_block_header(lines_sensi, i, line_split, group_nb, layout):

            pass_line = layout.block_length

            sensis = [
                float(x)
                for x in "".join(
                    lines_sensi[
                        i + headers_line_nb : i + headers_line_nb + ceil(group_nb / 5)
                    ]
                ).split()
            ]
            sensis = condense_binning(sensis, boundaries_idx=boundaries_idx)
            sensis = [f"{sensi:.6E}" for sensi in sensis]

            text = ""
            for idx, sensi in enumerate(sensis):
                if idx > 0 and idx % 5 == 0:
                    text += "\n"
                text += f"{sensi: >14}"
            text += "\n"

            if has_std_block:
                stds = [
                    float(x)
                    for x in "".join(
                        lines_sensi[
                            i
                            + headers_line_nb
                            + ceil(group_nb / 5) : i
                            + headers_line_nb
                            + ceil(group_nb / 5) * 2
                        ]
                    ).split()
                ]
                # Group-wise standard deviations are combined quadratically
                stds = condense_binning(
                    stds, std=True, boundaries_idx=boundaries_idx
                )
                for idx, std in enumerate(stds):
                    if idx > 0 and idx % 5 == 0:
                        text += "\n"
                    text += f"{std:.6E}".rjust(14)
                text += "\n"

            nb_value_lines = ceil(group_nb / 5) * (2 if has_std_block else 1)
            for idx in range(nb_value_lines):
                if idx == 0:
                    lines_output[i + headers_line_nb + idx] = text
                else:
                    lines_output[i + headers_line_nb + idx] = ""

    with open(output_sdf_path, "w") as f:
        f.writelines(lines_output)

    return None


@log_exec()
def format_sensi_to_dataframe(
    input_sdf_path: str,
    output_path: str = None,
    filter_min_ratio_sensi_abs=0.0,
    occurrences_rule="sum",
    mcnp=False,
    std=False,
):
    """
    SDF PARSER
    Function to parse the SDF file from TSUNAMI A or B formats and extract the sensitivities (and std) of the isotopes and reactions.

    Parameters
    ----------
    input_sdf_path : str
        Path to the input SDF file.
    output_path : str, optional
        Path to store the DataFrame as an Excel file. The default is None.
    filter_min_ratio_sensi_abs : float, optional
        Minimum ratio of the absolute sensitivity integral (for one isotope-reaction pair) to the sum of all absolute sensitivities. The default is 0.0.
    occurences_rule : str, optional
        Rule for handling occurrences of same isotope-reaction in one SDf file. Either "first", "last" or "sum", to chosse which one to consider. Defaults to "sum".
    mcnp : bool, optional
        Flag to be activated when parsing MCNP format of SDF file.
    std : bool, optional
        Flag to be activated for parsing standard deviations of sensitivity coefficients.

    Returns
    -------
    pd.DataFrame
        DataFrame containing the sensitivities (and standard deviations if asked). This DataFrame is included inside the class object Case.
    """

    _check_occurrences_rule(occurrences_rule)
    lines_sensi = _read_lines(input_sdf_path)
    sensi_df = _parse_sensitivities(
        lines_sensi,
        input_sdf_path,
        int(lines_sensi[1].split()[0]),
        filter_min_ratio_sensi_abs=filter_min_ratio_sensi_abs,
        occurrences_rule=occurrences_rule,
        mcnp=mcnp,
        std=std,
    )

    if output_path is not None:
        if output_path.endswith(".xlsx"):
            sensi_df.to_excel(output_path)
        elif os.path.isdir(output_path):
            xls_name = os.path.basename(input_sdf_path)[:-4] + ".sensi.xlsx"
            sensi_df.to_excel(os.path.join(output_path, xls_name))

    return sensi_df


def _check_occurrences_rule(occurrences_rule):
    if occurrences_rule not in ["sum", "first", "last"]:
        raise UserInputError(
            "The occurrence_rule argument to dictate how to parse mutliple iso-reac must be 'sum'/'first'/'last'."
        )


_MCNP_REAC_EXCEPT = {-2: 101, -3: 2}
_MCNP_ISO_SAB = {"h-ch2": 1001, "h-h2o": 1001}


def _is_parsed_reac(reac_id: str):
    """True if the reaction is registered in ``reac_trad`` (checked at each call, see ``register_reaction``)."""
    return reac_id in reac_trad or reac_id in ("-2", "-3")


def _parse_sensitivities(
    lines_sensi,
    input_sdf_path,
    group_nb,
    filter_min_ratio_sensi_abs=0.0,
    occurrences_rule="sum",
    mcnp=False,
    std=False,
):
    """Extract the region-integrated sensitivity profiles of an already read SDF file."""
    _check_occurrences_rule(occurrences_rule)

    dikt_sensi = {
        "ISO": [],
        "REAC": [],
        "SENSI": [],
        "SENSI_INTEGRAL": [],
        "STD_INTEGRAL": [],
        "SENSI_INTEGRAL_ABS": [],
    }
    if std:
        dikt_sensi["SENSI_STD"] = []
    # (iso, reac) -> row index in dikt_sensi
    row_index = {}

    iso_reac_micro_region = []
    # reaction ID -> isotopes, for the reactions not registered in reac_trad (ignored)
    unregistered_reacs = {}

    mcnp_reac_except = _MCNP_REAC_EXCEPT
    mcnp_iso_sab = _MCNP_ISO_SAB

    layout = _detect_layout(lines_sensi, group_nb)
    formatting = layout.formatting
    headers_line_nb = layout.headers_line_nb

    def convert_mcnp_iso_reac(line_split, iso, reac):
        """Convert MCNP isotope/reaction IDs. Returns None if the reaction must be skipped."""
        mcnp_iso = line_split[0].split(".")[0]
        if mcnp_iso.isdigit():
            iso = int(mcnp_iso)

        if mcnp_iso in mcnp_iso_sab.keys():
            warn(
                f"MCNP SDF format: Isotope {line_split[0]} with S-ab included converted to {mcnp_iso_sab[mcnp_iso]}."
            )
            iso = mcnp_iso_sab[mcnp_iso]

        if reac in mcnp_reac_except.keys():
            warn(
                f"MCNP SDF format: Reaction ID {reac} converted to {mcnp_reac_except[reac]} for isotope {line_split[0]} ({iso})."
            )
            reac = mcnp_reac_except[reac]
        elif reac < 0:
            warn(
                f"MCNP SDF format: the following reaction is not taken into account : reaction isotope {line_split[1]} ({reac}), isotope {line_split[0]} ({iso})."
            )
            return None

        return iso, reac

    sensi_profiles_nb = int(lines_sensi[2].split()[0])
    count_sensi_profiles = 0
    pass_line = 0

    for i, line in enumerate(lines_sensi):

        if pass_line != 0:
            pass_line -= 1
            continue

        line_split = line.split()

        if _is_block_header(lines_sensi, i, line_split, group_nb, layout):

            if count_sensi_profiles == sensi_profiles_nb:
                break

            pass_line = layout.block_length
            count_sensi_profiles += 1

            region_integrated = (
                formatting == "TSUNAMI-B" and lines_sensi[i + 1].split()[0] == "0"
            ) or (formatting == "TSUNAMI-A" and line_split[-2] == "0")
            parsed_reac = _is_parsed_reac(line_split[3])

            if region_integrated and not parsed_reac:
                unregistered_reacs.setdefault(line_split[3], set()).add(line_split[0])

            elif region_integrated:

                # Let's read the block of sensitivities values in one go and then pass all the lines until the next block (with the help of pass_line)
                sensi = _read_values(
                    lines_sensi, i + headers_line_nb, ceil(group_nb / 5)
                )
                if std:
                    sensi_std = _read_values(
                        lines_sensi,
                        i + headers_line_nb + ceil(group_nb / 5),
                        ceil(group_nb / 5),
                    )

                sensi_integ = float(lines_sensi[i + 3].split()[0])
                std_integ = float(lines_sensi[i + 3].split()[1])
                # sensi_integ_abs = float( lines_sensi[i+3].split()[2] )
                sensi_integ_abs = np.sum(np.abs(sensi))

                reac = int(line_split[3])
                iso = int(line_split[2])
                if mcnp:
                    converted = convert_mcnp_iso_reac(line_split, iso, reac)
                    if converted is None:
                        continue
                    iso, reac = converted

                occurrence_idx = row_index.get((iso, reac))

                if occurrence_idx != None:
                    if occurrences_rule == "sum":
                        if sensi_integ_abs != 0.0:
                            dikt_sensi["SENSI"][occurrence_idx] = (
                                np.array(dikt_sensi["SENSI"][occurrence_idx])
                                + np.array(sensi)
                            ).tolist()
                            dikt_sensi["SENSI_INTEGRAL"][occurrence_idx] = (
                                dikt_sensi["SENSI_INTEGRAL"][occurrence_idx]
                                + sensi_integ
                            )
                            dikt_sensi["SENSI_INTEGRAL_ABS"][occurrence_idx] = np.sum(
                                np.abs(dikt_sensi["SENSI"][occurrence_idx])
                            )
                            if isinstance(
                                dikt_sensi["STD_INTEGRAL"][occurrence_idx], float
                            ):
                                dikt_sensi["STD_INTEGRAL"][occurrence_idx] = [
                                    dikt_sensi["STD_INTEGRAL"][occurrence_idx],
                                    std_integ,
                                ]
                                if std:
                                    dikt_sensi["SENSI_STD"][occurrence_idx] = [
                                        dikt_sensi["SENSI_STD"][occurrence_idx],
                                        sensi_std,
                                    ]
                            elif isinstance(
                                dikt_sensi["STD_INTEGRAL"][occurrence_idx], list
                            ):
                                dikt_sensi["STD_INTEGRAL"][occurrence_idx].append(
                                    std_integ
                                )
                                if std:
                                    dikt_sensi["SENSI_STD"][occurrence_idx].append(
                                        sensi_std
                                    )

                        warn(
                            f"The sensitivities for the isotope {line_split[0]} / {iso} and the reaction {line_split[1]} / {reac} is being sum up with its previous encounter.{' But the current values are zeros anyway' if sensi_integ_abs == 0.0 else ''}"
                        )

                    elif occurrences_rule == "last":
                        dikt_sensi["SENSI"][occurrence_idx] = sensi
                        dikt_sensi["SENSI_INTEGRAL"][occurrence_idx] = sensi_integ
                        if std:
                            dikt_sensi["SENSI_STD"][occurrence_idx] = sensi_std
                        dikt_sensi["STD_INTEGRAL"][occurrence_idx] = std_integ
                        dikt_sensi["SENSI_INTEGRAL_ABS"][
                            occurrence_idx
                        ] = sensi_integ_abs
                        dikt_sensi["ISO"][occurrence_idx] = iso
                        dikt_sensi["REAC"][occurrence_idx] = reac

                        warn(
                            f"The previous encounter for the sensitivities of the isotope {line_split[0]} / {iso} and the reaction {line_split[1]} / {reac} is being ignored. New values have just been found (arg occurrences_rule:'last').{' But be carefull because its all zeros !' if sensi_integ_abs == 0.0 else ''}"
                        )

                    elif occurrences_rule == "first":
                        warn(
                            f"The sensitivities for the isotope {line_split[0]} / {iso} and the reaction {line_split[1]} / {reac} is being ignored. Its first encounter has already been stored (arg occurrences_rule:'first').{' But the current values are zeros anyway.' if sensi_integ_abs == 0.0 else ''}"
                        )

                else:
                    row_index[(iso, reac)] = len(dikt_sensi["ISO"])
                    dikt_sensi["SENSI"].append(sensi)
                    dikt_sensi["SENSI_INTEGRAL"].append(sensi_integ)
                    if std:
                        dikt_sensi["SENSI_STD"].append(sensi_std)
                    dikt_sensi["STD_INTEGRAL"].append(std_integ)
                    dikt_sensi["SENSI_INTEGRAL_ABS"].append(sensi_integ_abs)
                    dikt_sensi["ISO"].append(iso)
                    dikt_sensi["REAC"].append(reac)

                    if sensi_integ_abs == 0.0:
                        warn(
                            f"The sensitivities for the isotope {line_split[0]} / {iso} and the reaction {line_split[1]} / {reac} are all zeros."
                        )

            elif parsed_reac:
                reac = int(line_split[3])
                iso = int(line_split[2])
                if mcnp:
                    converted = convert_mcnp_iso_reac(line_split, iso, reac)
                    if converted is None:
                        continue
                    iso, reac = converted

                if (iso, reac) not in iso_reac_micro_region:
                    iso_reac_micro_region.append((iso, reac))

    for iso_reac in iso_reac_micro_region:
        if iso_reac not in row_index:
            warn(
                f"The isotope-reaction {iso_reac[0]} - {iso_reac[1]} has sensitivity data only for sub-regions of the case and not for the sum of all regions."
            )

    if unregistered_reacs:
        details = "; ".join(
            f"{reac} ({', '.join(sorted(isos))})"
            for reac, isos in sorted(
                unregistered_reacs.items(), key=lambda x: int(x[0])
            )
        )
        warn(
            f"The following reaction IDs of the file {input_sdf_path} are not registered in calins.reac_trad and their sensitivities are ignored: {details}. Register them with calins.register_reaction(reac_id, name) before reading the file to take them into account.",
            bypass_verbose=True,
        )

    for i in range(len(dikt_sensi["STD_INTEGRAL"])):
        if isinstance(dikt_sensi["STD_INTEGRAL"][i], list):
            sum_integ = 0
            sum_std = np.zeros(group_nb)
            for j, std_integ in enumerate(dikt_sensi["STD_INTEGRAL"][i]):
                sum_integ += std_integ**2
                if std:
                    sum_std += np.array(dikt_sensi["SENSI_STD"][i][j]) ** 2

            dikt_sensi["STD_INTEGRAL"][i] = sqrt(sum_integ)
            if std:
                dikt_sensi["SENSI_STD"][i] = np.sqrt(sum_std).tolist()

    sensi_df = pd.DataFrame(dikt_sensi)

    sensi_df = sensi_df[sensi_df["REAC"] != 0]

    sum_integ_abs = np.sum(
        sensi_df[sensi_df["REAC"] != 1]["SENSI_INTEGRAL_ABS"].to_list()
    )

    if filter_min_ratio_sensi_abs != 0.0:
        sensi_df = sensi_df[
            sensi_df["SENSI_INTEGRAL_ABS"] > sum_integ_abs * filter_min_ratio_sensi_abs
        ]

    sensi_df = sensi_df.sort_values(by=["ISO", "REAC"]).reset_index(drop=True)

    if sensi_df.empty:
        raise EmptyParsingError(
            f"No data was extracted from your sdf file : {input_sdf_path}"
        )

    return sensi_df
