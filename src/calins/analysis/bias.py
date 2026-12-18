"""Bias of a response after GLLSM assimilation."""

from pathlib import Path

import numpy as np
import pandas as pd

from .._logging import log_exec
from ..case import Case
from ..constants import reac_trad
from ..core.alignment import align_sensi_vectors, check_correspondences
from ..core.nuclides import convert_iso_id_to_string
from ..covariances import PosteriorNDCovariances
from ..exceptions import DimError, MissingDataError, UserInputError
from ..plotting.figures import plot_integrals_per_iso_reac, plot_profiles_per_iso_reac
from ..plotting.helpers import (
    align_trace_styles,
    build_vector_from_decomp,
    export_static_plotly_figure,
    normalize_filter_iso_reac_list,
    resolve_plotting_unit,
    select_top_iso_reac_pairs,
    validate_image_output_path,
)

__all__ = [
    "calcul_bias",
    "Bias",
]


@log_exec()
def calcul_bias(appl_case, assimilation):
    """
    Calculate the bias of an application case from the nuclear data adjustment of a GLLSM assimilation.

    Parameters
    ----------
    appl_case : str, Path, or Case object
        The application case for which the bias is calculated.
    assimilation : Assimilation or PosteriorNDCovariances object
        The assimilation object, or its posterior covariances (``Assimilation.post_cov_data``),
        carrying the relative adjustment of the nuclear data ``delta_mu``.

    Returns
    -------
    Bias object
        The bias object containing the bias value and decomposition.
    """

    from ..assimilation.gllsm import Assimilation

    if isinstance(assimilation, Assimilation):
        delta_mu = getattr(assimilation, "delta_mu", None)
        iso_reac_list = assimilation.iso_reac_list
        cov_mat = assimilation.cov_mat
        group_nb = assimilation.group_nb
    elif isinstance(assimilation, PosteriorNDCovariances):
        delta_mu = assimilation.delta_mu
        iso_reac_list = assimilation.assimilation_iso_reac_list
        cov_mat = assimilation.cov_mat
        group_nb = assimilation.group_nb
    else:
        raise TypeError(
            f"assimilation must be an Assimilation or a PosteriorNDCovariances object. Got {type(assimilation)}"
        )
    if delta_mu is None:
        raise MissingDataError(
            "No nuclear data adjustment (delta_mu) available: the GLLSM assimilation must have been computed (gllsm=True, run())."
        )

    if isinstance(appl_case, (Path, str)):

        appl_case = Case(sdf_path=appl_case)

    elif isinstance(appl_case, Case):
        appl_case = appl_case

    else:
        raise TypeError(
            f"Wrong sensitivity type for {appl_case}- Choose case, Path, or string"
        )

    if appl_case.group_nb != group_nb:
        raise DimError(
            f"The energy group number of the case {appl_case.casename} ({appl_case.group_nb}) is not equal to the one of the assimilation ({group_nb})."
        )

    # The sensitivity vector follows exactly the iso-reac list of delta_mu (zeros for the missing pairs)
    [sensi_vec] = align_sensi_vectors([appl_case], iso_reac_list)

    check_correspondences(
        sensi_vec=sensi_vec,
        cov_mat=cov_mat,
        iso_reac_list=iso_reac_list,
        group_nb=group_nb,
    )

    bias_post = Bias(
        appl_case=appl_case,
        sensi_vec=sensi_vec,
        resp_calc=appl_case.resp_calc,
        delta_mu=delta_mu,
        iso_reac_list=iso_reac_list,
    )

    return bias_post


class Bias:
    """
    Class to calculate the bias of a response based on the sensitivity vector and delta m (global nuclear data variation due to assimilation).
    The relative change in ND and sensitivity vectors are previously constructed and aligned when calling the function calcul_bias() (or inside the class Assimilation).
    This class is the output of the function calcul_bias().
    It contains the bias value and the decomposition of the bias into contributions from isotopes and reactions.

    Attributes
    -----------
    value : float
        The calculated bias value in pcm.
    decomposition : pd.DataFrame
        DataFrame containing the decomposition of the bias into contributions from isotopes and reactions.
    decomp_vec : list
        List of contributions to the bias from every isotopes, reactions and energy group (last step of vectors multiplication, before summing).
    appl_case : Case
        The application case object containing the response and sensitivity data.
    resp_calc : float
        The calculated response of the application case.
    iso_reac_list : list
        List of isotopes and reactions taken into account.
    iso_list : list
        List of isotopes taken into account.
    reac_list : list
        List of reactions taken into account.
    e_bins : list
        Energy bins.
    group_nb : int
        Number of energy groups.
    output_html_path : str, optional
        Path to save the output HTML file.

    Methods
    --------
    plot_profiles(output_path: str, plotting_unit="relative", format="png", iso_reac_list=None, traces_colors=None, dashed_traces=None, iso_list=None, title=None, yaxis_title=None, xaxis_title=None, height=600, width=1100, show=False):
        Exports static bias decomposition profiles for selected isotope-reaction pairs.
    plot_integrals(output_path: str, plotting_unit="relative", format="png", iso_reac_list=None, iso_list=None, reac_list=None, nb_top_iso_reac=20, title=None, yaxis_title=None, xaxis_title=None, height=600, width=1100, show=False):
        Exports static integral bias-contribution plots for selected or top-contributing isotope-reaction pairs.
    """

    def __init__(
        self, appl_case, sensi_vec, resp_calc, delta_mu, iso_reac_list
    ) -> None:

        self.appl_case = appl_case
        self.iso_reac_list = iso_reac_list
        self.iso_list = list(set([iso for iso, reac in iso_reac_list]))
        self.reac_list = list(set([reac for iso, reac in iso_reac_list]))
        self.resp_calc = resp_calc
        self.e_bins = appl_case.e_bins
        self.group_nb = self.appl_case.group_nb

        dikt = {
            "ISO": [],
            "REAC": [],
            "ISO_NAME": [],
            "REAC_NAME": [],
            "CASE SENSIB INTEGRAL": [],
            "CONTRIBUTION TO RELATIVE BIAS": [],
            "CONTRIBUTION INTEGRAL TO RELATIVE BIAS": [],
        }
        sum = 0
        decomp_vec = []
        for i, (iso, reac) in enumerate(iso_reac_list):

            sub_delta_mu = delta_mu[i * self.group_nb : (i + 1) * self.group_nb].copy()
            # Convert to C-E unit
            sub_delta_mu *= -1

            sub_sensi_vec = sensi_vec[i * self.group_nb : (i + 1) * self.group_nb]

            bias_partial_detail = [x * y for x, y in zip(sub_delta_mu, sub_sensi_vec)]
            decomp_vec += bias_partial_detail

            bias_partial = sub_sensi_vec @ sub_delta_mu

            sum += bias_partial

            sensi_df = appl_case.sensitivities

            if bias_partial != 0.0:

                dikt["ISO"].append(iso)
                dikt["REAC"].append(reac)
                dikt["ISO_NAME"].append(convert_iso_id_to_string(iso))
                dikt["REAC_NAME"].append(reac_trad.get(str(reac), f"REAC_{reac}"))
                dikt["CASE SENSIB INTEGRAL"].append(np.sum(sub_sensi_vec))
                dikt["CONTRIBUTION TO RELATIVE BIAS"].append(bias_partial_detail)
                dikt["CONTRIBUTION INTEGRAL TO RELATIVE BIAS"].append(bias_partial)

        self.decomp_vec = decomp_vec
        self.decomposition = pd.DataFrame(dikt)

        self.value = sum * 1e5 * resp_calc

    @log_exec()
    def plot_profiles(
        self,
        output_path: str,
        plotting_unit="relative",
        format="png",
        iso_reac_list=None,
        traces_colors=None,
        dashed_traces=None,
        iso_list=None,
        title=None,
        yaxis_title=None,
        xaxis_title=None,
        height=600,
        width=1100,
        show=False,
    ):
        """Export a static bias profile plot."""

        output_path = validate_image_output_path(output_path=output_path, format=format)
        val_factor, unit_str = resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        final_iso_reac_list, normalized_input_iso_reac_list = (
            normalize_filter_iso_reac_list(
                reference_iso_reac_list=self.iso_reac_list,
                iso_reac_list=iso_reac_list,
                iso_list=iso_list,
                require_target=True,
            )
        )

        traces_colors, dashed_traces = align_trace_styles(
            final_iso_reac_list=final_iso_reac_list,
            requested_iso_reac_list=normalized_input_iso_reac_list,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
        )

        vector = build_vector_from_decomp(
            decomp_vec=self.decomp_vec,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )

        fig = plot_profiles_per_iso_reac(
            vector=vector,
            iso_reac_list=final_iso_reac_list,
            e_bins=self.e_bins,
            factor=val_factor,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
            title=title if title else "Bias contribution profiles",
            xaxis_title=xaxis_title,
            yaxis_title=yaxis_title if yaxis_title else f"Bias ({unit_str})",
        )

        return export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )

    @log_exec()
    def plot_integrals(
        self,
        output_path: str,
        plotting_unit="relative",
        format="png",
        iso_reac_list=None,
        iso_list=None,
        reac_list=None,
        nb_top_iso_reac=20,
        title=None,
        yaxis_title=None,
        xaxis_title=None,
        height=600,
        width=1100,
        show=False,
    ):
        """Export a static bias integral plot."""

        output_path = validate_image_output_path(output_path=output_path, format=format)
        val_factor, unit_str = resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        if nb_top_iso_reac is not None and (
            not isinstance(nb_top_iso_reac, int) or nb_top_iso_reac <= 0
        ):
            raise UserInputError(
                "nb_top_iso_reac must be a strictly positive integer or None"
            )

        final_iso_reac_list, _ = normalize_filter_iso_reac_list(
            reference_iso_reac_list=self.iso_reac_list,
            iso_reac_list=iso_reac_list,
            iso_list=iso_list,
            reac_list=reac_list,
            default_to_all=True,
        )
        if iso_reac_list in [None, []] and iso_list in [None, []]:
            final_iso_reac_list = select_top_iso_reac_pairs(
                decomposition=self.decomposition,
                candidate_iso_reac_list=final_iso_reac_list,
                contrib_col="CONTRIBUTION INTEGRAL TO RELATIVE BIAS",
                nb_top_iso_reac=nb_top_iso_reac,
            )

        vector = build_vector_from_decomp(
            decomp_vec=self.decomp_vec,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )

        fig = plot_integrals_per_iso_reac(
            vector=vector,
            iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
            factor=val_factor,
            title=title if title else "Integral Bias Profiles",
            xaxis_title=xaxis_title,
            yaxis_title=yaxis_title if yaxis_title else f"Bias ({unit_str})",
        )

        return export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )
