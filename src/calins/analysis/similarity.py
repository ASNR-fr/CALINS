"""Similarity indices between two cases (E, SSR, G_CEA, G, Ck)."""

from math import sqrt
from pathlib import Path

import numpy as np
import pandas as pd

from .._logging import log_exec, warn
from ..case import Case
from ..constants import reac_trad
from ..core.alignment import (
    align_sensi_vectors,
    check_dimmensions,
    make_sensi_vectors,
    make_sensi_vectors_and_cov_matrix,
)
from ..core.nuclides import convert_iso_id_to_string
from ..covariances import NDCovariances
from ..datatypes import SimilarityResult
from ..exceptions import UserInputError

__all__ = [
    "calcul_E",
    "calcul_SSR",
    "calcul_G_CEA",
    "calcul_G",
    "calcul_Ck",
]


# ====================================================================================================


def _similarity_result(
    total_value, return_iso_reac_list, iso_reac_list, partial=None, decomposition=None
):
    """Return the bare value, or a :class:`SimilarityResult` when details are requested."""
    if not return_iso_reac_list and partial is None and decomposition is None:
        return total_value
    return SimilarityResult(
        total_value=total_value,
        iso_reac_list=iso_reac_list if return_iso_reac_list else None,
        partial=partial,
        decomposition=decomposition,
    )


def _per_iso_reac(appl_vec, bench_vec, group_nb):
    """Reshape two aligned sensitivity vectors to (iso-reac pairs, energy groups)."""
    return (
        np.asarray(appl_vec, dtype=float).reshape(-1, group_nb),
        np.asarray(bench_vec, dtype=float).reshape(-1, group_nb),
    )


def _decomposition(iso_reac_list, numerators, denominators):
    """Per iso-reac numerator/denominator table of the SSR and G_CEA indices."""
    return pd.DataFrame(
        {
            "ISO": [iso for iso, _ in iso_reac_list],
            "REAC": [reac for _, reac in iso_reac_list],
            "ISO_NAME": [convert_iso_id_to_string(iso) for iso, _ in iso_reac_list],
            "REAC_NAME": [
                reac_trad.get(str(reac), f"REAC_{reac}") for _, reac in iso_reac_list
            ],
            "SIMILARITY_NUMERATOR": list(numerators),
            "SIMILARITY_DENOMINATOR": list(denominators),
        }
    )


@log_exec()
def calcul_E(
    case_1,
    case_2,
    return_iso_reac_list=False,
    return_partial=False,
    iso_reac_list=None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
):
    """
    Calculate the E similarity coefficient between two cases.

    Parameters
    ----------
    case_1 : str, Path, or Case object
        The first case for which the E is calculated.
    case_2 : str, Path, or Case object
        The second case for which the E is calculated.
    return_iso_reac_list : bool, optional
        Flag to return the iso-reac list with the E value. Default is False.
    return_partial : bool, optional
        Flag to return the partial E values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY".
    iso_reac_list : list of tuples (int ISO, int REAC), optional
        The list of iso-reac pairs to consider. If None, all iso-reac pairs are used.
    reac_list : list of int or str, optional
        The list of reactions to consider. If None, all reactions are used.
    iso_list : list of int or str, optional
        The list of isotopes to consider. If None, all isotopes are used.
    exclude_iso : list of int or str, optional
        The list of isotopes to exclude. If None, no isotopes are excluded.
    exclude_reac : list of int or str, optional
        The list of reactions to exclude. If None, no reactions are excluded.

    Returns
    -------
    float
        The E similarity coefficient between the two cases.
    or
    SimilarityResult({"total_value":float, "iso_reac_list":list})
        If return_iso_reac_list is True, returns a SimilarityResult (read-only dict) with the E total value and the iso-reac list.
    or
    SimilarityResult({"total_value":float, "partial":pd.DataFrame})
        If return_partial is True, returns a SimilarityResult (read-only dict) with the E total value and the partial E values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY", "CONTRIBUTION TO TOTAL SIMILARITY".
    """
    cases = []
    for case_i in [case_1, case_2]:
        if isinstance(case_i, (Path, str)):

            cases.append(Case(sdf_path=case_i))

        elif isinstance(case_i, Case):
            cases.append(case_i)

        else:
            raise TypeError(
                f"Wrong sensitivity type for {case_i} - Choose case object, Path, or string"
            )

    if iso_reac_list != None:
        for i, pair in enumerate(iso_reac_list):
            if not isinstance(pair, tuple):
                raise UserInputError(
                    f"The isotope-reaction pair '{pair}' should be a tuple."
                )

    [sensi_vec1, sensi_vec2], iso_reac_list = make_sensi_vectors(
        cases_list=cases,
        operation="union",
        iso_reac_list=iso_reac_list,
        reac_list=reac_list,
        iso_list=iso_list,
        exclude_iso=exclude_iso,
        exclude_reac=exclude_reac,
    )

    denom_tot = np.linalg.norm(sensi_vec1) * np.linalg.norm(sensi_vec2)
    E = abs(sensi_vec1 @ sensi_vec2 / denom_tot if denom_tot != 0 else 0)

    if return_partial:
        partial = {
            "ISO": [],
            "REAC": [],
            "ISO_NAME": [],
            "REAC_NAME": [],
            "SIMILARITY": [],
            "CONTRIBUTION TO TOTAL SIMILARITY": [],
        }
        group_nb = cases[0].group_nb

        for i, (iso, reac) in enumerate(iso_reac_list):

            sub_sensi_vec1 = sensi_vec1[i * group_nb : (i + 1) * group_nb]
            sub_sensi_vec2 = sensi_vec2[i * group_nb : (i + 1) * group_nb]

            numerator = sub_sensi_vec1 @ sub_sensi_vec2
            denom = np.linalg.norm(sub_sensi_vec1) * np.linalg.norm(sub_sensi_vec2)
            E_sub = numerator / denom if denom != 0 else 1

            partial["ISO"].append(iso)
            partial["REAC"].append(reac)
            partial["ISO_NAME"].append(convert_iso_id_to_string(iso))
            partial["REAC_NAME"].append(reac_trad.get(str(reac), f"REAC_{reac}"))
            partial["SIMILARITY"].append(E_sub)
            partial["CONTRIBUTION TO TOTAL SIMILARITY"].append(
                numerator / denom_tot if denom_tot != 0 else 0
            )
        partial = pd.DataFrame(partial)
    else:
        partial = None

    return _similarity_result(E, return_iso_reac_list, iso_reac_list, partial=partial)


@log_exec()
def calcul_SSR(
    appl_case,
    bench_case,
    return_iso_reac_list=False,
    return_decomposition=False,
    iso_reac_list=None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
):
    """
    Calculate the Share Sensitivity Ratio between two cases.

    Parameters
    ----------
    appl_case : str, Path, or Case object
        The first case for which the SSR is calculated.
    bench_case : str, Path, or Case object
        The second case for which the SSR is calculated.
    return_iso_reac_list : bool, optional
        Flag to return the iso-reac list with the SSR value. Default is False.
    return_decomposition : bool, optional
        Flag to return the contributions to SSR numerator and denominator values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME",  "SIMILARITY_NUMERATOR", "SIMILARITY_DENOMINATOR".
    iso_reac_list : list of tuples (int ISO, int REAC), optional
        The list of iso-reac pairs to consider. If None, all iso-reac pairs are used.
    reac_list : list of int or str, optional
        The list of reactions to consider. If None, all reactions are used.
    iso_list : list of int or str, optional
        The list of isotopes to consider. If None, all isotopes are used.
    exclude_iso : list of int or str, optional
        The list of isotopes to exclude. If None, no isotopes are excluded.
    exclude_reac : list of int or str, optional
        The list of reactions to exclude. If None, no reactions are excluded.

    Returns
    -------
    float
        The SSR similarity coefficient between the two cases.
    or
    SimilarityResult({"total_value":float, "iso_reac_list":list})
        If return_iso_reac_list is True, returns a SimilarityResult (read-only dict) with the SSR total value and the iso-reac list.
    or
    SimilarityResult({"total_value":float, "partial":pd.DataFrame})
        If return_partial is True, returns a SimilarityResult (read-only dict) with the SSR total value and the partial SSR values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME",  "SIMILARITY_NUMERATOR", "SIMILARITY_DENOMINATOR".
    """
    if isinstance(appl_case, (Path, str)):

        appl_case = Case(sdf_path=appl_case)

    elif not isinstance(appl_case, Case):
        raise TypeError(
            f"Wrong sensitivity type for {appl_case}- Choose case object, Path, or string"
        )

    if isinstance(bench_case, (Path, str)):

        bench_case = Case(sdf_path=bench_case)

    elif not isinstance(bench_case, Case):
        raise TypeError(
            f"Wrong sensitivity type {bench_case}- Choose case object, Path, or string"
        )

    if iso_reac_list != None:
        for i, pair in enumerate(iso_reac_list):
            if not isinstance(pair, tuple):
                raise UserInputError(
                    f"The isotope-reaction pair '{pair}' should be a tuple."
                )

    [appl_vec, bench_vec], iso_reac_list = make_sensi_vectors(
        cases_list=[appl_case, bench_case],
        operation="first",
        iso_reac_list=iso_reac_list,
        reac_list=reac_list,
        iso_list=iso_list,
        exclude_iso=exclude_iso,
        exclude_reac=exclude_reac,
    )

    # One row per iso-reac pair, one column per energy group
    appl_mat, bench_mat = _per_iso_reac(appl_vec, bench_vec, appl_case.group_nb)
    abs_appl = np.abs(appl_mat)

    integ_abs_dec = abs_appl.sum(axis=1)
    SS_sum_dec = np.where(
        appl_mat * bench_mat > 0, np.minimum(abs_appl, np.abs(bench_mat)), 0.0
    ).sum(axis=1)

    integ_abs_appl_case = integ_abs_dec.sum()
    SS_tot = 0 if integ_abs_appl_case == 0 else SS_sum_dec.sum() / integ_abs_appl_case

    decomp = (
        _decomposition(iso_reac_list, SS_sum_dec, integ_abs_dec)
        if return_decomposition
        else None
    )
    return _similarity_result(
        SS_tot, return_iso_reac_list, iso_reac_list, decomposition=decomp
    )


@log_exec()
def calcul_G_CEA(
    appl_case,
    bench_case,
    return_iso_reac_list=False,
    return_decomposition=False,
    iso_reac_list=None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
):
    """
    Calculate the G similarity coefficient from CEA between two cases.

    Parameters
    ----------
    appl_case : str, Path, or Case object
        The first case for which the G is calculated.
    bench_case : str, Path, or Case object
        The second case for which the G is calculated.
    return_iso_reac_list : bool, optional
        Flag to return the iso-reac list with the G value. Default is False.
    iso_reac_list : list of tuples (int ISO, int REAC), optional
        The list of iso-reac pairs to consider. If None, all iso-reac pairs are used.
    return_decomposition : bool, optional
        Flag to return the contributions to G numerator and denominator as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME",  "SIMILARITY_NUMERATOR", "SIMILARITY_DENOMINATOR".
    reac_list : list of int or str, optional
        The list of reactions to consider. If None, all reactions are used.
    iso_list : list of int or str, optional
        The list of isotopes to consider. If None, all isotopes are used.
    exclude_iso : list of int or str, optional
        The list of isotopes to exclude. If None, no isotopes are excluded.
    exclude_reac : list of int or str, optional
        The list of reactions to exclude. If None, no reactions are excluded.

    Returns
    -------
    float
        The G similarity coefficient between the two cases.
    or
    SimilarityResult({"total_value":float, "iso_reac_list":list})
        If return_iso_reac_list is True, returns a SimilarityResult (read-only dict) with the G total value and the iso-reac list.
    or
    SimilarityResult({"total_value":float, "partial":pd.DataFrame})
        If return_partial is True, returns a SimilarityResult (read-only dict) with the G total value and the partial G values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY_NUMERATOR", "SIMILARITY_DENOMINATOR".
    """
    if isinstance(appl_case, (Path, str)):

        appl_case = Case(sdf_path=appl_case)

    elif not isinstance(appl_case, Case):
        raise TypeError(
            f"Wrong sensitivity type for {appl_case}- Choose case object, Path, or string"
        )

    if isinstance(bench_case, (Path, str)):

        bench_case = Case(sdf_path=bench_case)

    elif not isinstance(bench_case, Case):
        raise TypeError(
            f"Wrong sensitivity type for {bench_case} - Choose case object, Path, or string"
        )

    if iso_reac_list != None:
        for i, pair in enumerate(iso_reac_list):
            if not isinstance(pair, tuple):
                raise UserInputError(
                    f"The isotope-reaction pair '{pair}' should be a tuple."
                )

    [appl_vec, bench_vec], iso_reac_list = make_sensi_vectors(
        cases_list=[appl_case, bench_case],
        operation="first",
        iso_reac_list=iso_reac_list,
        reac_list=reac_list,
        iso_list=iso_list,
        exclude_iso=exclude_iso,
        exclude_reac=exclude_reac,
    )

    # One row per iso-reac pair, one column per energy group
    appl_mat, bench_mat = _per_iso_reac(appl_vec, bench_vec, appl_case.group_nb)

    integ_dec = appl_mat.sum(axis=1)
    G_sum_dec = np.where(
        appl_mat * bench_mat > 0,
        np.where(np.abs(appl_mat) >= np.abs(bench_mat), appl_mat - bench_mat, 0.0),
        appl_mat,
    ).sum(axis=1)

    integ_appl_case = integ_dec.sum()
    G_tot = 0 if integ_appl_case == 0 else 1 - (G_sum_dec.sum() / integ_appl_case)

    decomp = (
        _decomposition(iso_reac_list, integ_dec - G_sum_dec, integ_dec)
        if return_decomposition
        else None
    )
    return _similarity_result(
        G_tot, return_iso_reac_list, iso_reac_list, decomposition=decomp
    )


@log_exec()
def calcul_G(
    case_1,
    case_2,
    return_iso_reac_list=False,
    return_partial=False,
    iso_reac_list=None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
):
    """
    Calculate the G similarity coefficient between two cases (SCALE formula, Eq. 6.8.49).

    Parameters
    ----------
    case_1 : str, Path, or Case object
        The first case for which the G is calculated.
    case_2 : str, Path, or Case object
        The second case for which the G is calculated.
    return_iso_reac_list : bool, optional
        Flag to return the iso-reac list with the G value. Default is False.
    return_partial : bool, optional
        Flag to return the partial G values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY".
    iso_reac_list : list of tuples (int ISO, int REAC), optional
        The list of iso-reac pairs to consider. If None, all iso-reac pairs are used.
    reac_list : list of int or str, optional
        The list of reactions to consider. If None, all reactions are used.
    iso_list : list of int or str, optional
        The list of isotopes to consider. If None, all isotopes are used.
    exclude_iso : list of int or str, optional
        The list of isotopes to exclude. If None, no isotopes are excluded.
    exclude_reac : list of int or str, optional
        The list of reactions to exclude. If None, no reactions are excluded.

    Returns
    -------
    float
        The G similarity coefficient between the two cases.
    or
    SimilarityResult({"total_value":float, "iso_reac_list":list})
        If return_iso_reac_list is True, returns a SimilarityResult (read-only dict) with the G total value and the iso-reac list.
    or
    SimilarityResult({"total_value":float, "partial":pd.DataFrame})
        If return_partial is True, returns a SimilarityResult (read-only dict) with the G total value and the partial G values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY", "CONTRIBUTION TO TOTAL SIMILARITY".
    """
    cases = []
    for case_i in [case_1, case_2]:
        if isinstance(case_i, (Path, str)):
            cases.append(Case(sdf_path=case_i))
        elif isinstance(case_i, Case):
            cases.append(case_i)
        else:
            raise TypeError(
                f"Wrong sensitivity type for {case_i} - Choose case object, Path, or string"
            )

    if iso_reac_list != None:
        for i, pair in enumerate(iso_reac_list):
            if not isinstance(pair, tuple):
                raise UserInputError(
                    f"The isotope-reaction pair '{pair}' should be a tuple."
                )

    [sensi_vec1, sensi_vec2], iso_reac_list = make_sensi_vectors(
        cases_list=cases,
        operation="union",
        iso_reac_list=iso_reac_list,
        reac_list=reac_list,
        iso_list=iso_list,
        exclude_iso=exclude_iso,
        exclude_reac=exclude_reac,
    )

    norm_sq_1 = np.linalg.norm(sensi_vec1) ** 2
    norm_sq_2 = np.linalg.norm(sensi_vec2) ** 2
    denom_tot = norm_sq_1 + norm_sq_2

    if denom_tot == 0:
        G = 0.0
    else:
        G = (2.0 * sensi_vec1 @ sensi_vec2) / denom_tot

    if return_partial:
        partial = {
            "ISO": [],
            "REAC": [],
            "ISO_NAME": [],
            "REAC_NAME": [],
            "SIMILARITY": [],
            "CONTRIBUTION TO TOTAL SIMILARITY": [],
        }
        group_nb = cases[0].group_nb

        for i, (iso, reac) in enumerate(iso_reac_list):
            sub_vec1 = sensi_vec1[i * group_nb : (i + 1) * group_nb]
            sub_vec2 = sensi_vec2[i * group_nb : (i + 1) * group_nb]

            denom = np.linalg.norm(sub_vec1) ** 2 + np.linalg.norm(sub_vec2) ** 2
            numerator = 2.0 * sub_vec1 @ sub_vec2
            G_sub = numerator / denom if denom != 0 else 0.0

            partial["ISO"].append(iso)
            partial["REAC"].append(reac)
            partial["ISO_NAME"].append(convert_iso_id_to_string(iso))
            partial["REAC_NAME"].append(reac_trad.get(str(reac), f"REAC_{reac}"))
            partial["SIMILARITY"].append(G_sub)
            partial["CONTRIBUTION TO TOTAL SIMILARITY"].append(
                numerator / denom_tot if denom_tot != 0 else 0
            )
        partial = pd.DataFrame(partial)
    else:
        partial = None

    return _similarity_result(G, return_iso_reac_list, iso_reac_list, partial=partial)


@log_exec()
def calcul_Ck(
    case_1,
    case_2,
    cov_data,
    return_iso_reac_list=False,
    return_partial=False,
    iso_reac_list=None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
):
    """
    Calculate the Ck similarity coefficient between two cases using a covariance DataFrame.

    Parameters
    ----------
    case_1 : str, Path, or Case object
        The first case for which the Ck is calculated.
    case_2 : str, Path, or Case object
        The second case for which the Ck is calculated.
    cov_data : NDCovariances or Assimilation
        The covariance data as NDCovariances object or Assimilation object (posterior covariances).
        The posterior covariances of an assimilation can also be given as a PosteriorNDCovariances
        object (``Assimilation.post_cov_data``), which accepts the filters below.
    return_iso_reac_list : bool, optional
        Flag to return the iso-reac list with the Ck value. Default is False.
    return_partial : bool, optional
        Flag to return the partial Ck values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY".
    iso_reac_list : list of tuples (int ISO, int REAC), optional
        The list of iso-reac pairs to consider. If None, all iso-reac pairs are used.
    reac_list : list of int or str, optional
        The list of reactions to consider. If None, all reactions are used.
    iso_list : list of int or str, optional
        The list of isotopes to consider. If None, all isotopes are used.
    exclude_iso : list of int or str, optional
        The list of isotopes to exclude. If None, no isotopes are excluded.
    exclude_reac : list of int or str, optional
        The list of reactions to exclude. If None, no reactions are excluded.

    Returns
    -------
    float
        The Ck similarity coefficient between the two cases.
    or
    SimilarityResult({"total_value":float, "iso_reac_list":list})
        If return_iso_reac_list is True, returns a SimilarityResult (read-only dict) with the Ck total value and the iso-reac list.
    or
    SimilarityResult({"total_value":float, "partial":pd.DataFrame})
        If return_partial is True, returns a SimilarityResult (read-only dict) with the Ck total value and the partial Ck values as a pd.DataFrame with columns : "ISO", "REAC", "ISO_NAME", "REAC_NAME", "SIMILARITY", "CONTRIBUTION TO TOTAL SIMILARITY (COVAR WITH OTHER ISO-REAC INCLUDED)".
    """

    from ..assimilation.gllsm import Assimilation

    cases = []
    for case_i in [case_1, case_2]:
        if isinstance(case_i, (Path, str)):

            cases.append(Case(sdf_path=case_i))

        elif isinstance(case_i, Case):
            cases.append(case_i)

        else:
            raise TypeError(
                f"Wrong sensitivity type for {case_i} - Choose case object, Path, or string"
            )

    if iso_reac_list != None:
        for i, pair in enumerate(iso_reac_list):
            if not isinstance(pair, tuple):
                raise UserInputError(
                    f"The isotope-reaction pair '{pair}' should be a tuple."
                )

    if isinstance(cov_data, NDCovariances):

        [sensi_vec1, sensi_vec2], cov_mat, iso_reac_list = (
            make_sensi_vectors_and_cov_matrix(
                cases_list=cases,
                cov_data=cov_data,
                iso_reac_list=iso_reac_list,
                reac_list=reac_list,
                iso_list=iso_list,
                exclude_iso=exclude_iso,
                exclude_reac=exclude_reac,
                operation="union",
            )
        )
        check_dimmensions(
            casename=cases[0].casename,
            sensi_vec=sensi_vec1,
            cov_mat=cov_mat,
            iso_reac_list=iso_reac_list,
        )

    elif isinstance(cov_data, Assimilation):

        if (
            iso_reac_list != None
            or reac_list != None
            or iso_list != None
            or exclude_iso != None
        ):
            warn(
                "The list of iso-reac taking into account is fixed by the object Assimilation in argument. If you need to restrict the list of iso-reac, insert a NDCovariances object (e.g. the posterior covariances 'Assimilation.post_cov_data') as argument 'cov_data'."
            )

        iso_reac_list = cov_data.iso_reac_list

        [sensi_vec1, sensi_vec2] = align_sensi_vectors(cases, iso_reac_list)

        cov_mat = getattr(cov_data, "cov_mat_post", None)
        if cov_mat is None:
            raise UserInputError(
                "The Assimilation object has no posterior covariance matrix (GLLSM assimilation not performed)."
            )

        check_dimmensions(
            casename=cases[0].casename,
            sensi_vec=sensi_vec1,
            cov_mat=cov_mat,
            iso_reac_list=iso_reac_list,
        )

    else:
        raise TypeError(
            f"cov_data must be NDCovariances or Assimilation object. Got {type(cov_data)}"
        )

    denom_tot = (sensi_vec1 @ cov_mat @ sensi_vec1) * (
        sensi_vec2 @ cov_mat @ sensi_vec2
    )
    sensi_vec1_covar = sensi_vec1 @ cov_mat
    if denom_tot == 0:
        Ck = 0
    else:
        Ck = (sensi_vec1_covar @ sensi_vec2) / sqrt(denom_tot)

    if return_partial:
        partial = {
            "ISO": [],
            "REAC": [],
            "ISO_NAME": [],
            "REAC_NAME": [],
            "SIMILARITY": [],
            "CONTRIBUTION TO TOTAL SIMILARITY (COVAR WITH OTHER ISO-REAC INCLUDED)": [],
        }
        group_nb = cases[0].group_nb

        for i, (iso, reac) in enumerate(iso_reac_list):

            sub_cov_mat = cov_mat[
                i * group_nb : (i + 1) * group_nb, i * group_nb : (i + 1) * group_nb
            ]
            sub_sensi_vec1 = sensi_vec1[i * group_nb : (i + 1) * group_nb]
            sub_sensi_vec2 = sensi_vec2[i * group_nb : (i + 1) * group_nb]

            denom = (sub_sensi_vec1 @ sub_cov_mat @ sub_sensi_vec1) * (
                sub_sensi_vec2 @ sub_cov_mat @ sub_sensi_vec2
            )

            numerator = sub_sensi_vec1 @ sub_cov_mat @ sub_sensi_vec2
            if denom == 0:
                Ck_sub = 0
            else:
                Ck_sub = numerator / sqrt(denom)

            partial["ISO"].append(iso)
            partial["REAC"].append(reac)
            partial["ISO_NAME"].append(convert_iso_id_to_string(iso))
            partial["REAC_NAME"].append(reac_trad.get(str(reac), f"REAC_{reac}"))
            partial["SIMILARITY"].append(Ck_sub)

            numerator_covar = (
                sensi_vec1_covar[i * group_nb : (i + 1) * group_nb] @ sub_sensi_vec2
            )
            partial[
                "CONTRIBUTION TO TOTAL SIMILARITY (COVAR WITH OTHER ISO-REAC INCLUDED)"
            ].append(numerator_covar / sqrt(denom_tot) if denom_tot != 0 else 0)
        partial = pd.DataFrame(partial)
    else:
        partial = None

    return _similarity_result(Ck, return_iso_reac_list, iso_reac_list, partial=partial)
