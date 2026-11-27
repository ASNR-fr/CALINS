"""Comparison of the sensitivities of two cases."""

from pathlib import Path

import pandas as pd

from .._logging import write_and_print
from ..case import Case
from ..exceptions import SensInputError

__all__ = [
    "compare_sensitivities",
    "compare_row",
    "is_values_in_agreement",
]


def compare_sensitivities(
    case1,
    case2,
    sigma_nb_target=4,
    tol_on_total_sensi_percent=0.1,
    tol_between_sensi_percent=0.0,
    results_format="terminal",
):
    """Compare integral sensitivities for each isotope-reaction and display values outside sigma_target sigma.

    results_format : "terminal" (print the disagreeing pairs and return the DataFrame),
    "dataframe" or "string". Returns None if every pair is in agreement.
    """

    if isinstance(case1, (Path, str)):
        case1 = Case(sdf_path=case1)
    elif isinstance(case1, Case):
        pass
    else:
        raise SensInputError("bad type for case1")

    if isinstance(case2, (Path, str)):
        case2 = Case(sdf_path=case2)
    elif isinstance(case2, Case):
        pass
    else:
        raise SensInputError("bad type for case2")

    if not (type(sigma_nb_target) == int or type(sigma_nb_target) == float):
        raise SensInputError(f"bad type for sigma_target: {type(sigma_nb_target)}")
    if sigma_nb_target < 0.0:
        raise SensInputError("value for sigma_target must be positive")

    list_values_results = ["terminal", "dataframe", "string"]
    if results_format not in list_values_results:
        raise SensInputError(
            f"value of results_format must be choosen in {list_values_results}"
        )

    if tol_on_total_sensi_percent < 0.0 or tol_between_sensi_percent < 0.0:
        raise SensInputError("value for tol must be >= 0.")

    case1_sens = case1.sensitivities.sort_values(by=["ISO", "REAC"]).reset_index(
        drop=True
    )
    case2_sens = case2.sensitivities.sort_values(by=["ISO", "REAC"]).reset_index(
        drop=True
    )

    case1_sens["key"] = case1_sens.apply(lambda row: (row["ISO"], row["REAC"]), axis=1)
    case2_sens["key"] = case2_sens.apply(lambda row: (row["ISO"], row["REAC"]), axis=1)
    commun_keys = set(case1_sens["key"]).intersection(set(case2_sens["key"]))
    # write_and_print(len(commun_keys))

    unique_keys_case1 = set(case1_sens["key"]) - set(case2_sens["key"])
    unique_keys_case2 = set(case2_sens["key"]) - set(case1_sens["key"])
    case1_sens_common = (
        case1_sens[case1_sens["key"].isin(commun_keys)]
        .drop(columns=["key"])
        .sort_values(by=["ISO", "REAC"])
        .reset_index(drop=True)
    )
    case2_sens_common = (
        case2_sens[case2_sens["key"].isin(commun_keys)]
        .drop(columns=["key"])
        .sort_values(by=["ISO", "REAC"])
        .reset_index(drop=True)
    )
    sum_abs_sensi_1 = case1_sens_common["SENSI_INTEGRAL_ABS"].sum()
    sum_abs_sensi_2 = case2_sens_common["SENSI_INTEGRAL_ABS"].sum()

    case_1_sens_unique = (
        case1_sens[case1_sens["key"].isin(unique_keys_case1)]
        .drop(columns=["key"])
        .sort_values(by=["ISO", "REAC"])
        .reset_index(drop=True)
    )
    case_2_sens_unique = (
        case2_sens[case2_sens["key"].isin(unique_keys_case2)]
        .drop(columns=["key"])
        .sort_values(by=["ISO", "REAC"])
        .reset_index(drop=True)
    )

    # write_and_print(case1_sens_common)
    # write_and_print(case2_sens_common)

    not_in_agreement = case1_sens_common.apply(
        lambda row: not compare_row(
            row, case2_sens_common.loc[row.name], sigma_nb_target=sigma_nb_target
        ),
        axis=1,
    )
    case1_not_in_agreement = case1_sens_common[not_in_agreement]
    case2_not_in_agreement = case2_sens_common[not_in_agreement]

    # write_and_print(case1_not_in_agreement)
    # write_and_print(case2_not_in_agreement)

    case_not_in_agreement = case1_not_in_agreement[
        ["ISO", "REAC", "SENSI_INTEGRAL", "STD_INTEGRAL", "SENSI_INTEGRAL_ABS"]
    ]
    case_not_in_agreement = case_not_in_agreement.rename(
        columns={
            "SENSI_INTEGRAL": "SENSI_INTEGRAL_1",
            "STD_INTEGRAL": "STD_INTEGRAL_1",
            "SENSI_INTEGRAL_ABS": "SENSI_INTEGRAL_ABS_1",
        }
    )
    case_not_in_agreement = pd.concat(
        [
            case_not_in_agreement,
            case2_not_in_agreement[
                ["SENSI_INTEGRAL", "STD_INTEGRAL", "SENSI_INTEGRAL_ABS"]
            ],
        ],
        axis=1,
    )
    case_not_in_agreement = case_not_in_agreement.rename(
        columns={
            "SENSI_INTEGRAL": "SENSI_INTEGRAL_2",
            "STD_INTEGRAL": "STD_INTEGRAL_2",
            "SENSI_INTEGRAL_ABS": "SENSI_INTEGRAL_ABS_2",
        }
    )
    case_not_in_agreement["%SUM_ABS_1"] = (
        100 * case_not_in_agreement["SENSI_INTEGRAL_ABS_1"] / float(sum_abs_sensi_1)
    )
    case_not_in_agreement["%SUM_ABS_2"] = (
        100 * case_not_in_agreement["SENSI_INTEGRAL_ABS_2"] / float(sum_abs_sensi_2)
    )
    case_not_in_agreement_reduce = case_not_in_agreement[
        (case_not_in_agreement["%SUM_ABS_1"] > tol_on_total_sensi_percent)
        | (case_not_in_agreement["%SUM_ABS_2"] > tol_on_total_sensi_percent)
    ]
    if tol_between_sensi_percent > 0.0:
        case_not_in_agreement_reduce = case_not_in_agreement_reduce[
            abs(
                1
                - (
                    case_not_in_agreement_reduce["SENSI_INTEGRAL_1"]
                    / case_not_in_agreement_reduce["SENSI_INTEGRAL_2"]
                )
            )
            >= (tol_between_sensi_percent / 100)
        ]

    # write_and_print("agreement")
    # write_and_print(case_not_in_agreement_reduce)

    if not case_not_in_agreement_reduce.empty:
        if results_format == "string":
            results = str(case_not_in_agreement_reduce)
        elif results_format == "dataframe":
            results = case_not_in_agreement_reduce
        elif results_format == "terminal":
            write_and_print(
                f"Sensitivities not in agreement within {sigma_nb_target} sigma:\n{case_not_in_agreement_reduce}",
                bypass_verbose=True,
            )
            results = case_not_in_agreement_reduce
    else:
        if results_format == "terminal":
            write_and_print(
                f"All common sensitivities are in agreement within {sigma_nb_target} sigma.",
                bypass_verbose=True,
            )
        results = None

    return results


def compare_row(row1, row2, sigma_nb_target):
    return is_values_in_agreement(
        row1["SENSI_INTEGRAL"],
        row2["SENSI_INTEGRAL"],
        row1["STD_INTEGRAL"],
        row2["STD_INTEGRAL"],
        sigma_nb_target=sigma_nb_target,
    )


def is_values_in_agreement(val1, val2, sigma1, sigma2, sigma_nb_target):
    """test if val1 and val2 are in agreement within tol sigma"""

    if val1 < val2:
        val1, val2 = val2, val1
        sigma1, sigma2 = sigma2, sigma1

    if (val1 - sigma_nb_target * sigma1) <= (val2 + sigma_nb_target * sigma2):
        return True
    else:
        return False
