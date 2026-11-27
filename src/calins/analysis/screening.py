"""Screening of the most sensitive cases among a set of cases."""

import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .._logging import log_exec, warn, write_and_print
from ..case import Case
from ..core.nuclides import convert_iso_string_to_id
from ..exceptions import MissingDataError, UserInputError

__all__ = [
    "filter_cases",
    "filter_common_data",
    "find_sensitive_cases_for_combination",
    "find_sensitive_cases",
    "build_sensitive_dataframe",
    "display_most_sensitive_cases",
    "plot_sensitivity_heatmap",
    "sort_case_sensitivities",
    "display_dataframe",
]


# ====================================================================================================


def filter_cases(
    dict_data,
    to_keep=None,
    to_exclude=None,
):
    """
    Filter the list of cases based on keep and exclude patterns.

    Parameters
    -----------
    dict_data : dict
        [Required] Dictionnary with containing all cases
    to_keep : list of str, optional
        Patterns of cases to keep. Defaults to None, i.e. keeping all cases.
    to_exclude : list of str, optional
        Patterns of cases to exclude. Defaults to None, i.e. excluding no cases.

    Returns
    --------
    list
        List of case names.
    """
    cases = list(dict_data.keys())
    if to_keep:
        cases = [c for c in cases if any([k.lower() in c.lower() for k in to_keep])]
    if to_exclude:
        cases = [
            c for c in cases if not any([k.lower() in c.lower() for k in to_exclude])
        ]
    return cases


def filter_common_data(dict_sensitivity):

    all_cases = [set(data["data"].keys()) for data in dict_sensitivity.values()]
    common_cases = set.intersection(*all_cases) if all_cases else set()

    filtered_dict = {}

    for combination, data in dict_sensitivity.items():
        filtered_data = {
            case: info for case, info in data["data"].items() if case in common_cases
        }

        if filtered_data:
            filtered_dict[combination] = filtered_data

    return filtered_dict


def find_sensitive_cases_for_combination(
    dict_data,
    cases,
    isotope,
    reaction,
    energy_region,
    sensitivity_threshold=None,
    fraction_threshold=None,
    integrate_data=False,
    normalize_lethargy=False,
):
    # Sub-function to process a single combination for find_sensitive_cases

    if sensitivity_threshold is None:
        sensitivity_threshold = 0

    if fraction_threshold is None:
        fraction_threshold = 0

    dict_sensitive = {
        "search_criteria": {
            "isotope": isotope,
            "reaction": reaction,
            "energy_region": energy_region,
            "sensitivity_threshold": sensitivity_threshold,
            "fraction_threshold": fraction_threshold,
            "integrate_data": integrate_data,
            "normalize_lethargy": normalize_lethargy,
        },
        "data": {},
    }

    if isinstance(isotope, str):
        isotope = convert_iso_string_to_id(isotope)

    if not isinstance(reaction, int):
        raise UserInputError("Reactions must be specified as integers")

    for case in cases:
        case_data = dict_data[case]
        energy_indices, energy_bins = case_data.filter_energy_bins(energy_region)

        try:
            sensi_values = case_data.get_filtered_sensitivity_by_energy_region(
                isotope, reaction, energy_region, normalize_lethargy=normalize_lethargy
            )

            sensi_integral = case_data.get_integral_sensitivity_value(
                isotope, reaction, absolute_value=True
            )

            if integrate_data and not normalize_lethargy:
                sensi_values = [np.sum(sensi_values)]
                energy_bins = [energy_bins[0], energy_bins[-1]]
            if integrate_data and normalize_lethargy:
                raise UserInputError(
                    "The integrate_data option cannot be enabled with data normalized to lethargy"
                )
            sensitive_bins = [
                {
                    "value": sensi_values[i],
                    "e_bin": [energy_bins[i], energy_bins[i + 1]],
                }
                for i in range(len(sensi_values))
                if np.abs(sensi_values[i]) > sensitivity_threshold
                and np.abs(sensi_values[i]) / sensi_integral > fraction_threshold
            ]
            if sensitive_bins:
                max_index, max_value = max(
                    enumerate(sensi_values), key=lambda x: np.abs(x[1])
                )
                max_sensitivity = {
                    "value": max_value,
                    "e_bin": [energy_bins[max_index], energy_bins[max_index + 1]],
                }
                dict_sensitive["data"][case] = {
                    "sensitive_bins": sensitive_bins,
                    "max_sensitivity": max_sensitivity,
                }
        except MissingDataError:
            # Skip the case if required data is missing
            continue

    return dict_sensitive


@log_exec()
def find_sensitive_cases(
    dict_data,
    cases,
    isotopes,
    reactions,
    energy_regions,
    sensitivity_threshold=None,
    fraction_threshold=None,
    integrate_data=True,
    normalize_lethargy=False,
):
    """
    Identifies cases with sensitivities above specified thresholds within selected isotopes, reactions, and energy regions.

    Parameters
    ----------
    dict_data : dict
        [Required] Dictionary containing sensitivity data for each case.
    cases : list
        [Required] List of case_id to analyze for sensitivity.
    isotopes : list of int or str
        [Required] Isotope(s) to analyze (e.g., 92235 or U235). Can be a single isotope or a list.
    reactions : list of int
        [Required] Nuclear reaction(s) to analyze (e.g., 18). Can be a single reaction or a list.
    energy_regions : list of str or list of lists
        [Required] Energy region(s) over which sensitivity is evaluated. Can be a string, a list of strings, or a list of sublists
        (each sublist should have length 2 energy limits [Upper limit, Lower limit]).
    sensitivity_threshold : float, optional
        Minimum sensitivity value for a bin to be considered significant. Default is None (interpreted as 0).
    fraction_threshold : float, optional
        Minimum fraction of total sensitivity for a bin to be considered significant. Default is None (interpreted as 0).
    integrate_data : bool, optional
        If True, integrates sensitivity values across the energy region. Cannot be used with `normalize_lethargy`.
        Default is True.
    normalize_lethargy : bool, optional
        If True, normalizes sensitivity values to lethargy. Cannot be used with `integrate_data`. Default is False.

    Returns
    -------
    dict
        A dictionary containing two keys:
        - "search_criteria": A dictionary summarizing the criteria used for the search.
        - "data": The filtered sensitivity data matching the specified criteria.
    """

    inputs = [isotopes, reactions, energy_regions]
    converted_inputs = [[arg] if isinstance(arg, (int, str)) else arg for arg in inputs]

    isotopes, reactions, energy_regions = converted_inputs

    if not all(isinstance(arg, list) for arg in [isotopes, reactions, energy_regions]):
        raise TypeError(
            "All inputs (isotopes, reactions, energy_regions) must be of type list."
        )

    if not (len(isotopes) == len(reactions) == len(energy_regions)):
        raise ValueError(
            "All input lists (isotopes, reactions, energy_regions) must have the same length."
        )

    for item in energy_regions:
        if isinstance(item, list):
            if len(item) != 2:
                raise ValueError(
                    "Each sublist in energy_regions must have a length of 2."
                )
        elif not isinstance(item, str):
            raise TypeError(
                "Each element in energy_regions must be either a string or a list of length 2."
            )

    matched_cases = set(cases)
    dict_temp = {}

    for isotope, reaction, energy_region in zip(isotopes, reactions, energy_regions):

        sensitivity = find_sensitive_cases_for_combination(
            dict_data,
            cases,
            isotope,
            reaction,
            energy_region,
            sensitivity_threshold,
            fraction_threshold,
            integrate_data,
            normalize_lethargy,
        )

        if not isinstance(energy_region, (str)):
            energy_region_str = f"{energy_region[0]}_{energy_region[1]}"
        else:
            energy_region_str = energy_region

        dict_temp[f"{isotope}-{reaction}-{energy_region}"] = sensitivity

    filtered_data = filter_common_data(dict_temp)

    dict_sensitive = {
        "search_criteria": {
            "isotopes": isotopes,
            "reactions": reactions,
            "energy_regions": energy_regions,
            "sensitivity_threshold": sensitivity_threshold,
            "fraction_threshold": fraction_threshold,
            "integrate_data": integrate_data,
            "normalize_lethargy": normalize_lethargy,
        },
        "data": filtered_data,
    }

    return dict_sensitive


def build_sensitive_dataframe(dict_sensitive):
    """
    Converts a dictionary of sensitivity data into a DataFrame with each `case_id` as a row.
    Each unique `isotope-reaction-energy` combination creates two columns: one for `max_value` and one for `e_bin`.
    Also adds an `absolute_sum` column, which is the sum of absolute max sensitivity values for each `case_id`.

    Arugments :
    ---------
    dict_sensitive : dict
        [Required] Nested dictionary with sensitivity data organized by `isotope-energy` combinations and `case_id`s.

    Returns
    --------
    pd.DataFrame
        DataFrame with rows for each `case_id`, columns for `max_value`, `e_bin` per combination, and `absolute_sum` for total sensitivity. Sorted by `absolute_sum` in descending order.
        If no sensitive cases meet the criteria, the function warns and returns `None`.
    """
    records = []

    # Traverse the nested dictionary to extract values in a pivot-friendly format

    if not dict_sensitive.items():
        warn(
            "No cases sensitive to the specified criteria were found",
            bypass_verbose=True,
        )
        return None

    else:
        for combination, case_ids in dict_sensitive.items():

            for case_id, case_id_data in case_ids.items():
                # Create a dictionary for each case_id to store values under column names based on isotope-energy
                temp_record = {"case_id": case_id}

                # Extract max_sensitivity information
                max_sensitivity = case_id_data.get("max_sensitivity", {})
                max_sensitivity_value = max_sensitivity.get("value")
                max_sensitivity_e_bin = max_sensitivity.get("e_bin")

                # Add max sensitivity data to temp_record using isotope-energy as prefix
                temp_record[f"{combination}-max_value"] = max_sensitivity_value
                temp_record[f"{combination}-e_bin"] = max_sensitivity_e_bin

                records.append(temp_record)

        # Convert the list of dictionaries into a DataFrame
        df = pd.DataFrame(records)
        # Pivot the DataFrame to ensure that each `case_id` has a unique row
        df_pivoted = df.pivot_table(index="case_id", aggfunc="first").reset_index()

        # Calculate the sensitivity sum of absolute values
        # Select only the max_sensitivity_value columns for summing
        sensitivity_columns = [
            col for col in df_pivoted.columns if col.endswith("-max_value")
        ]
        df_pivoted["absolute_sum"] = df_pivoted[sensitivity_columns].abs().sum(axis=1)

        # Sort by the sensitivity sum in descending order
        df_pivoted = df_pivoted.sort_values(
            by="absolute_sum", ascending=False
        ).reset_index(drop=True)

        # Order columns as case_id, absolute_sum, alternating max_sensitivity and e_bin columns
        ordered_columns = ["case_id", "absolute_sum"]

        # Add max_sensitivity and e_bin columns in the desired alternating order
        for combination, case_ids in dict_sensitive.items():
            ordered_columns.append(f"{combination}-max_value")
            ordered_columns.append(f"{combination}-e_bin")

        # Reorder the columns
        df_pivoted = df_pivoted[ordered_columns]
        df_pivoted.index = range(1, len(df_pivoted) + 1)

        return df_pivoted


@log_exec()
def display_most_sensitive_cases(dict_sensitive, max_number_of_cases_displayed=50):
    """
    Display the most sensitive cases for each combination in the sensitivity dictionary, sorting sensitivities within each combination.
    This function prints a formatted table showing the rank, case name, maximum sensitivity value across bins,
    and the associated energy bin for each of the most sensitive cases, sorted within each combination.

    Parameters
    -----------
    dict_sensitive : dict
        [Required] Dictionary containing sensitivity data and search criteria.
    max_number_of_cases_displayed : int, optional
        Maximum number of cases to display per combination. Default is 50.
    """

    search_criteria = dict_sensitive["search_criteria"]
    isotopes = search_criteria["isotopes"]
    reactions = search_criteria["reactions"]
    energy_regions = search_criteria["energy_regions"]
    normalize_lethargy = search_criteria["normalize_lethargy"]
    integrate_data = search_criteria["integrate_data"]
    sensitivity_threshold = search_criteria["sensitivity_threshold"]
    fraction_threshold = search_criteria["fraction_threshold"]

    # Convert search criteria to strings for display
    sensitivity_threshold_str = (
        f"sensitivity_threshold = {sensitivity_threshold}"
        if sensitivity_threshold
        else "no sensitivity_threshold"
    )
    fraction_threshold_str = (
        f"fraction_threshold = {fraction_threshold}"
        if fraction_threshold
        else "no fraction_threshold"
    )
    data_type = "integral" if integrate_data else "per bin"
    normalization = "per unit lethargy" if normalize_lethargy else "raw"
    criteria_str = f"({sensitivity_threshold_str} ; {fraction_threshold_str})"
    settings_str = f"using {data_type}, {normalization} sensitivities:"

    if len(isotopes) > 1:
        message = (
            f"Displaying sensitive cases {criteria_str} for reactions {reactions} "
            f"of isotopes {isotopes} in energy regions {energy_regions}, {settings_str}\n"
            "\nInformation: only cases sensitive to all specified combinations will be displayed.\n"
        )
    else:
        message = (
            f"Displaying sensitive cases {criteria_str} for reaction {reactions[0]} "
            f"of isotope {isotopes[0]} in energy region {energy_regions[0]}, {settings_str}\n"
        )

    # Build dataframe
    df_sensitive = build_sensitive_dataframe(dict_sensitive["data"])

    if df_sensitive is not None:
        num_rows = df_sensitive.shape[0]

        if num_rows > max_number_of_cases_displayed:
            message += f"\n{num_rows} sensitive cases were found. Displaying the first {max_number_of_cases_displayed}:\n\n"
        else:
            message += f"\n{num_rows} sensitive cases were found:\n\n"

        # Set display options to show all rows and columns without truncation
        pd.options.display.max_rows = None
        pd.options.display.max_columns = None
        pd.options.display.width = None

        # Display
        message += f"{'=' * 40}\n{df_sensitive.head(max_number_of_cases_displayed)}\n{'=' * 40}\n"
        write_and_print(message)

        # Reset to default after displaying to avoid excessive outputs in future
        pd.reset_option("display.max_rows")
        pd.reset_option("display.max_columns")
        pd.reset_option("display.width")


@log_exec()
def plot_sensitivity_heatmap(
    dict_data,
    cases,
    isotopes,
    reactions,
    sensitivity_threshold=None,
    fraction_threshold=None,
    user_energy_bins=None,
    title=None,
    namefig=None,
    save_logfile=True,
):
    """
    Generates a sensitivity heatmap for given isotopes and reactions across specified energy bins.

    Parameters
    -----------
    dict_data : dict
        [Required] Dictionary containing the sensitivity data.
    cases : list
        [Required] List of cases to analyze.
    isotopes : list of int or str
        [Required] List of isotopes to be considered.
    reactions : list of int
        [Required] List of reactions to be considered.
    sensitivity_threshold : float, optional
        The minimum sensitivity value to consider a bin as significant. Default is None (interpreted as 0).
    fraction_threshold : float, optional
        The minimum fraction of the total sensitivity to consider a bin as significant. Default is None (interpreted as 0).
    user_energy_bins : list, optional
        Custom energy bins to use. If not provided, a default set of bins will be used. Default is None.
    title : str, optional
        Title of the heatmap. Default is None.
    namefig : str, optional
        Filename for the saved heatmap image. Default is None.
    save_logfile : bool, optional
        Whether to save a log file with details of sensitive cases. Default is True.

    Returns
    --------
        The function saves the heatmap as an image file and optionally a log file.
    """
    write_and_print(
        f"Generating a sensitivity heatmap for isotopes {isotopes} and reactions {reactions} (sensitivity_threshold = {sensitivity_threshold} ; fraction_threshold = {fraction_threshold}):"
    )

    if user_energy_bins is None:
        energy_bins = np.array(
            [2e7, 1e6, 1e5, 1e4, 1e3, 1e2, 1e1, 1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5]
        )
    else:
        energy_bins = user_energy_bins

    num_bins = len(energy_bins) - 1
    num_reactions = len(isotopes) * len(reactions)

    data = np.full((num_reactions, num_bins), np.nan)

    reactions_str = []

    for reaction in reactions:
        if reaction == -2:
            reactions_str.append(101)
        else:
            reactions_str.append(reaction)

    iso_reac_list = [
        f"{isotope}-{reaction}" for isotope in isotopes for reaction in reactions_str
    ]

    dict_sensitive_cases = {}
    total_sensitive_cases = []
    for i, (isotope, reaction) in enumerate(
        [(iso, reac) for iso in isotopes for reac in reactions]
    ):
        write_and_print(f"- Treating {isotope}-{reaction}")
        dict_sensitive_cases[f"{isotope}-{reaction}"] = {}
        dict_sensitive_cases[f"{isotope}-{reaction}"]["total"] = []

        for j in range(num_bins):
            current_bin = list(energy_bins[j : j + 2])

            sensitivity = find_sensitive_cases_for_combination(
                dict_data,
                cases,
                isotope,
                reaction,
                current_bin,
                sensitivity_threshold,
                fraction_threshold,
                integrate_data=True,
                normalize_lethargy=False,
            )

            sensitive_cases = sorted(
                (
                    (case, np.round(details["max_sensitivity"]["value"], 6))
                    for case, details in sensitivity["data"].items()
                ),
                key=lambda item: np.abs(item[1]),
                reverse=True,
            )

            dict_sensitive_cases[f"{isotope}-{reaction}"][
                f"{current_bin}"
            ] = sensitive_cases

            for case in sensitive_cases:
                if (
                    case[0]
                    not in dict_sensitive_cases[f"{isotope}-{reaction}"]["total"]
                ):
                    dict_sensitive_cases[f"{isotope}-{reaction}"]["total"].append(
                        case[0]
                    )

            num_sensitive = len(list(sensitivity["data"].keys()))

            if num_sensitive > 0:
                data[i, j] = num_sensitive

        total_sensitive_cases.append(
            len(dict_sensitive_cases[f"{isotope}-{reaction}"]["total"])
        )

    log_energy_bins = np.log10(energy_bins)

    fig, ax1 = plt.subplots(figsize=(12, 6))
    cax = ax1.pcolormesh(
        log_energy_bins, np.arange(len(iso_reac_list) + 1), data, cmap="jet"
    )

    ax1.set_xlabel("Energy [eV]")
    ax1.set_ylabel("Isotope/Material and Interaction")

    ax1.set_yticks(np.arange(len(iso_reac_list)) + 0.5)
    ax1.set_yticklabels(iso_reac_list)

    energy_labels = [10**i for i in range(-5, 8)]
    ax1.set_xticks(np.log10(energy_labels))
    ax1.set_xticklabels([f"$10^{{{int(np.log10(e))}}}$" for e in energy_labels])

    # Add text annotations in each cell
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            if not np.isnan(data[i, j]):
                ax1.text(
                    log_energy_bins[j]
                    + (log_energy_bins[j + 1] - log_energy_bins[j]) / 2,
                    i + 0.5,
                    int(data[i, j]),
                    ha="center",
                    va="center",
                    color="white",
                )

    ax2 = ax1.twinx()
    ax2.set_ylim(ax1.get_ylim())
    ax2.set_yticks(np.arange(len(iso_reac_list)) + 0.5)
    ax2.set_yticklabels([f"{int(total)}" for total in total_sensitive_cases])
    ax2.set_ylabel("Number of Unique Cases", labelpad=10)

    cbar = fig.colorbar(cax, ax=ax1, pad=0.10)
    cbar.set_label("Number of Cases")

    title = "" if title is None else title

    namefig = (
        "heatmap-"
        + "_".join(map(str, isotopes))
        + "-"
        + "_".join(map(str, reactions))
        + ".png"
        if namefig is None
        else namefig
    )

    ax1.set_title(title)

    plt.savefig(namefig, dpi=300, bbox_inches="tight")
    write_and_print(f"{namefig} successfully generated")

    if save_logfile is True:
        base, extension = os.path.splitext(namefig)
        namelog = f"log_{base}.txt"
        with open(namelog, "w") as logfile:
            logfile.write(
                f"Summary of sensitivity heatmap for isotopes {isotopes} and reactions {reactions} (sensitivity_threshold = {sensitivity_threshold} ; fraction_threshold = {fraction_threshold}):\n\n"
            )
            for idx, (iso_reac, details) in enumerate(dict_sensitive_cases.items()):
                logfile.write(f"{iso_reac}:\n")
                for bin_range, cases in details.items():
                    if bin_range != "total":
                        logfile.write(f"  Energy bin {bin_range} (sorted): {cases}\n")
                logfile.write(f"  Total sensitive cases (unsorted): {details['total']}")
                if idx < len(dict_sensitive_cases) - 1:
                    logfile.write("\n\n")
        write_and_print(f"{namelog} successfully generated")


@log_exec()
def sort_case_sensitivities(
    case,
    energy_region="all",
    integrate_data=True,
    normalize_lethargy=False,
    iso_list=None,
    reac_list=None,
):
    """
    Sorts case sensitivities by their maximum absolute sensitivity value.

    Parameters
    -----------
    case : str, Path, or Case instance
        [Required] The case object or path to the sensitivity data file.
    energy_region : str, optional, default="all"
        Energy region over which sensitivity is evaluated. Can be a string or a list with format [Upper limit, Lower limit].
    integrate_data : bool, optional, default=True
        If True, integrates the sensitivity data over the energy range.
    normalize_lethargy : bool, optional, default=False
        If True, normalizes data to lethargy (cannot be used with integrate_data).
    iso_list : list of int or str, optional
        List of isotopes to keep. If None, includes all isotopes from the case.
    reac_list : list of int, optional
        List of reactions to keep. If None, includes all reactions from the case.

    Returns
    --------
    pd.DataFrame
        A DataFrame sorted by maximum absolute sensitivity value, containing:
        - 'ISO': Isotope
        - 'REAC': Reaction
        - 'MAX_SENSI_VALUE': Maximum sensitivity value
        - 'ENERGY_BINS': Corresponding energy bins
    """

    if isinstance(case, (Path, str)):
        case = Case(sdf_path=case)
    elif not isinstance(case, Case):
        raise TypeError(
            f"Invalid sensitivity type for {case} - Choose Case, Path, or string"
        )

    if not isinstance(iso_list, (list, type(None))):
        raise TypeError("iso_list must be None or a list")

    if not isinstance(reac_list, (list, type(None))):
        raise TypeError("reac_list must be None or a list")

    energy_indices, energy_bins = case.filter_energy_bins(energy_region)

    iso_reac_pairs = list(zip(case.sensitivities["ISO"], case.sensitivities["REAC"]))

    if not iso_list:
        iso_list = list({isotope for isotope, _ in iso_reac_pairs})
    else:
        iso_list = [
            iso if isinstance(iso, int) else convert_iso_string_to_id(iso)
            for iso in iso_list
        ]

    if not reac_list:
        reac_list = list({reaction for _, reaction in iso_reac_pairs})
    else:
        for reac in reac_list:
            if not isinstance(reac, int):
                raise UserInputError("Reactions must be specified as integers")

    dict_data = {"ISO": [], "REAC": [], "MAX_SENSI_VALUE": [], "ENERGY_BINS": []}

    for isotope, reaction in iso_reac_pairs:
        try:
            if isotope in iso_list and reaction in reac_list:
                sensi_values = case.get_filtered_sensitivity_by_energy_region(
                    isotope,
                    reaction,
                    energy_region,
                    normalize_lethargy=normalize_lethargy,
                )

                if integrate_data and not normalize_lethargy:
                    sensi_values = [np.sum(sensi_values)]
                    energy_bins = [energy_bins[0], energy_bins[-1]]
                elif integrate_data and normalize_lethargy:
                    raise UserInputError(
                        "The integrate_data option cannot be enabled with data normalized to lethargy"
                    )

                max_index, max_value = max(
                    enumerate(sensi_values), key=lambda x: np.abs(x[1])
                )
                dict_data["ISO"].append(isotope)
                dict_data["REAC"].append(reaction)
                dict_data["MAX_SENSI_VALUE"].append(max_value)
                dict_data["ENERGY_BINS"].append(
                    [energy_bins[max_index], energy_bins[max_index + 1]]
                )

        except MissingDataError:
            continue  # Skip missing data cases

    df = pd.DataFrame(dict_data)
    df.sort_values(by="MAX_SENSI_VALUE", ascending=False, inplace=True, key=abs)
    df.index = range(1, len(df) + 1)

    if df.empty:
        warn("No data matching the specified criteria was found", bypass_verbose=True)

    return df


@log_exec()
def display_dataframe(df, max_number_of_rows_displayed=30):
    """
    Displays a clean and formatted output of the first X rows of a DataFrame in the terminal.

    Parameters
    -----------
    df : pd.DataFrame
        [Required] The DataFrame to display.
    max_number_of_rows_displayed : int, optional (default=30)
        The maximum number of rows to display.
    """
    if df is None or df.empty:
        warn("Dataframe is empty.", bypass_verbose=True)
    else:
        num_rows = df.shape[0]

        if num_rows > max_number_of_rows_displayed:
            message = f"Showing the first {max_number_of_rows_displayed} rows out of {num_rows} total:\n\n"
        else:
            message = "Displaying the full dataframe:\n\n"

        # Set display options to show all rows and columns without truncation
        pd.options.display.max_rows = None
        pd.options.display.max_columns = None
        pd.options.display.width = None

        # Display
        message += f"{'=' * 40}\n{df.head(max_number_of_rows_displayed)}\n{'=' * 40}\n"
        write_and_print(message)

        # Reset to default after displaying to avoid excessive outputs in future
        pd.reset_option("display.max_rows")
        pd.reset_option("display.max_columns")
        pd.reset_option("display.width")
