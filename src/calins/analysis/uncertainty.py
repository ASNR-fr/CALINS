"""Prior/posterior uncertainty of a response (sandwich rule)."""

from math import sqrt
from pathlib import Path

import pandas as pd

from .._logging import log_exec, warn
from ..case import Case
from ..constants import reac_trad
from ..core.alignment import (
    align_sensi_vectors,
    check_correspondences,
    check_dimmensions,
    make_sensi_vectors_and_cov_matrix,
)
from ..core.nuclides import convert_iso_id_to_string
from ..covariances import NDCovariances
from ..exceptions import UserInputError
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
from ..reporting.uncertainty_report import UncertaintyReportMixin

__all__ = [
    "calcul_uncertainty",
    "Uncertainty",
]


@log_exec()
def calcul_uncertainty(
    appl_case,
    cov_data,
    iso_reac_list=None,
    reac_list: list = None,
    iso_list: list = None,
    exclude_iso: list = None,
    exclude_reac: list = None,
    output_html_path=None,
    isotopes_to_detail=[],
):
    """
    Calculate the uncertainty of an application case using a covariances Dataframe.

    Parameters
    ----------
    appl_case : str, Path, or Case object
        The application case for which the uncertainty is calculated.
    cov_data : NDCovariances or Assimilation
        The covariance data as NDCovariances object or Assimilation object (posterior covariances).
        The posterior covariances of an assimilation can also be given as a PosteriorNDCovariances
        object (``Assimilation.post_cov_data``), which accepts the filters below.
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
    isotopes_to_detail : list, optional
        List of isotopes (ID) to provide detailed variances-covariances (as heatmaps) in the HTML outputfile.

    Returns
    -------
    Uncertainty object
        The uncertainty object containing the uncertainty value, decomposition, and a function to store the results inside a HTML file.
    """
    from ..assimilation.gllsm import Assimilation

    if isinstance(appl_case, (Path, str)):

        appl_case = Case(sdf_path=appl_case)

    elif isinstance(appl_case, Case):
        appl_case = appl_case

    else:
        raise TypeError(
            f"Wrong sensitivity type for {appl_case}- Choose case, Path, or string"
        )

    if iso_reac_list != None:
        for i, pair in enumerate(iso_reac_list):
            if not isinstance(pair, tuple):
                raise UserInputError(
                    f"The isotope-reaction pair '{pair}' should be a tuple."
                )

    if isinstance(cov_data, NDCovariances):

        [sensi_vec], cov_mat, iso_reac_list = make_sensi_vectors_and_cov_matrix(
            cases_list=[appl_case],
            cov_data=cov_data,
            iso_reac_list=iso_reac_list,
            reac_list=reac_list,
            iso_list=iso_list,
            exclude_iso=exclude_iso,
            exclude_reac=exclude_reac,
        )

    elif isinstance(cov_data, Assimilation):

        if (
            iso_reac_list != None
            or reac_list != None
            or iso_list != None
            or exclude_iso != None
            or exclude_reac != None
        ):
            warn(
                "The list of iso-reac taking into account is fixed by the object Assimilation in argument. If you need to restrict the list of iso-reac, insert a NDCovariances object (e.g. the posterior covariances 'Assimilation.post_cov_data') as argument 'cov_data'."
            )

        iso_reac_list = cov_data.iso_reac_list

        [sensi_vec] = align_sensi_vectors([appl_case], iso_reac_list)

        cov_mat = cov_data.cov_mat_post

    else:
        raise TypeError(
            f"cov_data must be NDCovariances or Assimilation object. Got {type(cov_data)}"
        )

    check_dimmensions(
        casename=appl_case.casename,
        sensi_vec=sensi_vec,
        cov_mat=cov_mat,
        iso_reac_list=iso_reac_list,
    )
    check_correspondences(
        sensi_vec=sensi_vec,
        cov_mat=cov_mat,
        iso_reac_list=iso_reac_list,
        group_nb=appl_case.group_nb,
    )

    unc = Uncertainty(
        appl_case=appl_case,
        cov_data=cov_data,
        sensi_vec=sensi_vec,
        resp_calc=appl_case.resp_calc,
        cov_mat=cov_mat,
        iso_reac_list=iso_reac_list,
        output_html_path=output_html_path,
        isotopes_to_detail=isotopes_to_detail,
    )

    return unc


class Uncertainty(UncertaintyReportMixin):
    """
    Class to calculate the uncertainty of a response based on the covariance matrix and sensitivity vector.
    The covariances matrix and sensitivity vectors are previously constructed and aligned when calling the function calcul_uncertainty().
    This class is the output of the function calcul_uncertainty().
    It contains the uncertainty value and the decomposition of the uncertainty into contributions from isotopes and reactions.

    Attributes
    -----------
    value : float
        The calculated uncertainty value in pcm.
    decomposition : pd.DataFrame
        A DataFrame containing the decomposition of the uncertainty into contributions from isotopes and reactions.
    appl_case : Case
        The application case object containing the response and sensitivity data.
    cov_data : NDCovariances or Assimilation
        Covariance data object (NDCovariances or Assimilation object).
    __sensi_vec : np.ndarray
        The sensitivity vector.
    resp_calc : float
        The calculated response of the application case.
    __cov_mat : np.ndarray
        The covariance matrix.
    decomp_vec : list
        List of contributions to the uncertainty from every isotopes, reactions and energy group (last step of matrix multiplication, before summing and square rooting).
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
    export_to_html(output_html_path, plotting_unit="pcm", isotopes_to_detail=[])
        Exports the results of the uncertainty calculation to an HTML file with interactive plots.
    plot_profiles(output_path: str, plotting_unit="relative", format="png", iso_reac_list=None, traces_colors=None, dashed_traces=None, iso_list=None, title=None, yaxis_title=None, xaxis_title=None, height=600, width=1100, show=False):
        Exports static uncertainty decomposition profiles for selected isotope-reaction pairs.
    plot_integrals(output_path: str, plotting_unit="relative", format="png", iso_reac_list=None, iso_list=None, reac_list=None, nb_top_iso_reac=20, title=None, yaxis_title=None, xaxis_title=None, height=600, width=1100, show=False):
        Exports static integral uncertainty-contribution plots for selected or top-contributing isotope-reaction pairs.
    """

    def __init__(
        self,
        appl_case,
        cov_data,
        sensi_vec,
        resp_calc,
        cov_mat,
        iso_reac_list,
        output_html_path=None,
        plotting_unit="pcm",
        isotopes_to_detail=[],
    ) -> None:
        """
        Initialize the Uncertainty class.

        Parameters
        -----------
        appl_case : Case
            The application case object containing the response and sensitivity data.
        cov_data : NDCovariances or Assimilation
            Covariance data as NDCovariances object or Assimilation object.
        sensi_vec : np.ndarray
            The sensitivity vector.
        resp_calc : float
            The calculated response of the application case.
        cov_mat : np.ndarray
            The covariance matrix.
        iso_reac_list : list
            List of isotopes and reactions taken into account.
        output_html_path : str, optional
            Path to save the output HTML file.
        plotting_unit : str, optional
            Unit for the sensitivity coefficients and uncertainty/bias contributions when plotted. Can be "relative" or "pcm". Defaults to "relative".
        isotopes_to_detail : list, optional
            List of isotopes (ID) to provide detailed variances-covariances (as heatmaps) in the HTML outputfile.
        """
        self.appl_case = appl_case
        self.cov_data = cov_data
        self.iso_reac_list = iso_reac_list
        self.iso_list = list(set([iso for iso, reac in iso_reac_list]))
        self.reac_list = list(set([reac for iso, reac in iso_reac_list]))
        self.resp_calc = resp_calc
        self.e_bins = appl_case.e_bins
        self.group_nb = self.appl_case.group_nb
        self.output_html_path = output_html_path

        dikt = {
            "ISO": [],
            "REAC": [],
            "ISO_NAME": [],
            "REAC_NAME": [],
            "CASE SENSIB INTEGRAL": [],
            "CONTRIBUTION TO RELATIVE UNC_SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)": [],
            "CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)": [],
            "CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (FROM AUTO-CORRELATION ONLY)": [],
        }
        rel_variance = 0
        decomp_vec = []

        sensi_df = appl_case.sensitivities
        sensi_lookup = {}
        for idx, row in sensi_df.iterrows():
            key = (row["ISO"], row["REAC"])
            sensi_lookup[key] = row["SENSI_INTEGRAL"]

        full_sensi_cov = sensi_vec @ cov_mat  # shape: (n_total,)

        for i, (iso, reac) in enumerate(iso_reac_list):

            sub_sensi_vec = sensi_vec[i * self.group_nb : (i + 1) * self.group_nb]

            unc_partial_covar_full = full_sensi_cov[
                i * self.group_nb : (i + 1) * self.group_nb
            ]
            unc_partial_covar_detail = unc_partial_covar_full * sub_sensi_vec
            decomp_vec.extend(unc_partial_covar_detail)
            unc_partial_covar = unc_partial_covar_full @ sub_sensi_vec
            unc_partial_var = (
                sub_sensi_vec
                @ cov_mat[
                    i * self.group_nb : (i + 1) * self.group_nb,
                    i * self.group_nb : (i + 1) * self.group_nb,
                ]
                @ sub_sensi_vec
            )

            rel_variance += unc_partial_covar

            integral = sensi_lookup.get((iso, reac), None)

            dikt["ISO"].append(iso)
            dikt["REAC"].append(reac)
            dikt["ISO_NAME"].append(convert_iso_id_to_string(iso))
            dikt["REAC_NAME"].append(reac_trad.get(str(reac), f"REAC_{reac}"))
            dikt["CASE SENSIB INTEGRAL"].append(integral)
            dikt[
                "CONTRIBUTION TO RELATIVE UNC_SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)"
            ].append(unc_partial_covar_detail)
            dikt[
                "CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)"
            ].append(unc_partial_covar)
            dikt[
                "CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (FROM AUTO-CORRELATION ONLY)"
            ].append(unc_partial_var)

        self.decomp_vec = decomp_vec
        self.decomposition = pd.DataFrame(dikt)

        if rel_variance < 0:
            warn(
                f"Uncertainty - negative relative variance ({rel_variance:.3E}) for case {appl_case.casename}: the covariance matrix is not positive semi-definite. The reported uncertainty is sqrt(|variance|)."
            )
        self.value = sqrt(abs(rel_variance)) * 1e5 * resp_calc

        self.__sensi_vec = sensi_vec
        self.__cov_mat = cov_mat

        if output_html_path is not None:
            self.export_to_html(
                output_html_path=self.output_html_path,
                plotting_unit=plotting_unit,
                isotopes_to_detail=isotopes_to_detail,
            )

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
        """
        Export a static uncertainty profile plot.

        Parameters
        ----------
        output_path : str
            Output image path.
        plotting_unit : str, optional
            Either ``"relative"`` or ``"pcm"``.
        format : str, optional
            Output format among ``png``, ``jpg``, ``jpeg`` and ``pdf``.
        iso_reac_list : list, optional
            Subset of isotope-reaction pairs to plot.
        traces_colors : list, optional
            List of trace colors.
        dashed_traces : list, optional
            Boolean list controlling dashed traces.
        iso_list : list, optional
            Restrict to a subset of isotopes.
        title : str, optional
            Custom title.
        yaxis_title : str, optional
            Custom y-axis label.
        xaxis_title : str, optional
            Custom x-axis label.
        height : int, optional
            Plot height.
        width : int, optional
            Plot width.
        show : bool, optional
            If ``True``, display the figure.
        """
        output_path = validate_image_output_path(output_path=output_path, format=format)
        val_factor, unit_str = resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc, squared=True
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
            title=title if title else "Uncertainty decomposition profiles",
            xaxis_title=xaxis_title,
            yaxis_title=(
                yaxis_title
                if yaxis_title
                else f"Unc² ({unit_str}²) (covariances included)"
            ),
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
        """Export a static uncertainty integral plot."""

        output_path = validate_image_output_path(output_path=output_path, format=format)
        val_factor, unit_str = resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc, squared=True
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
                contrib_col="CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)",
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
            title=title if title else "Integral contribution to relative uncertainty²",
            xaxis_title=xaxis_title,
            yaxis_title=(
                yaxis_title
                if yaxis_title
                else f"Unc² ({unit_str}²) (covariances included)"
            ),
        )

        return export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )
