"""HTML report of an uncertainty calculation."""

import plotly.graph_objects as go

from .._logging import log_exec
from ..constants import reac_trad
from ..core.nuclides import convert_iso_id_to_string, convert_iso_string_to_id
from ..covariances import NDCovariances
from ..plotting.figures import plot_submatrix
from ..plotting.helpers import (
    build_interactive_covariance_figures,
    build_interactive_integral_profile_figures,
    build_interactive_sensitivity_figures,
    build_lethargy_vector,
    resolve_plotting_unit,
    validate_html_output_path,
)
from .html import (
    LOGO_PATH,
    HTML_end,
    apply_interactive_report_layout,
    create_html_table,
    create_html_tabs,
    offline_control,
    pkg_fullname,
)

__all__ = [
    "UncertaintyReportMixin",
]


class UncertaintyReportMixin:
    """HTML report of an :class:`~calins.analysis.uncertainty.Uncertainty`."""

    @log_exec()
    def export_to_html(
        self, output_html_path: str, plotting_unit="pcm", isotopes_to_detail=[]
    ):
        """
        Export the results of the uncertainty calculation to an HTML file.
        It contains the uncertainty value and the decomposition of the uncertainty into contributions from isotopes and reactions.

        Parameters
        -----------
        output_html_path : str
            [Required] Path to save the output HTML file.
        plotting_unit : str, optional
            Unit for the sensitivity coefficients and uncertainty/bias contributions when plotted. Can be "relative" or "pcm". Defaults to "relative".
        isotopes_to_detail : list, optional
            List of isotopes (ID) to provide detailed variances-covariances (as heatmaps) in the HTML outputfile.
        """
        from ..assimilation.gllsm import Assimilation

        output_html_path = validate_html_output_path(output_html_path)
        HTML_intro, plotlyjs_fig_include = offline_control()
        if output_html_path is None:
            return None

        if not isinstance(isotopes_to_detail, list):
            isotopes_to_detail = [isotopes_to_detail]

        logo_path = LOGO_PATH
        text_intro = ""
        text_intro += f'<div style="display:flex; align-items:center; justify-content:center; gap:20px;"><img src="{logo_path}" width="110" height="110"></div>'
        text_intro += f"<h3><center>{pkg_fullname}</center></h3>"
        text_intro += "<h2><center><u>Sandwich formula results</u></center></h2>"
        text_intro += f"<h3>Application case : {self.appl_case.casename}</h3>"

        headers = [
            "Calculated response of application case",
            "Uncertainty a priori",
            "Energy groups number",
        ]
        headers = ["<b>" + h + ":</b>" for h in headers]

        results = [
            f"{self.resp_calc} +/- {self.appl_case.sigma_resp_calc}",
            f"{int(round(self.value))} pcm",
            self.group_nb,
        ]

        table_res = create_html_table(headers=[], lines=[headers, results])

        val_factor, unit_str = resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        case_vec_per_unit_lethargy = build_lethargy_vector(
            reference_iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
            getter=self.appl_case.get_normalized_lethargy_sensitivity,
            fallback_to_zeros=True,
        )

        (
            trace_case_sensi_integrals,
            trace_case_sensi_profiles,
            trace_case_sensi_profiles_lethargy,
        ) = build_interactive_sensitivity_figures(
            vector=self._Uncertainty__sensi_vec,
            lethargy_vector=case_vec_per_unit_lethargy,
            iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
            e_bins=self.e_bins,
            factor=val_factor,
            unit_str=unit_str,
            title_prefix="Application case",
        )

        dec_trace_integ, dec_trace = build_interactive_integral_profile_figures(
            vector=self.decomp_vec,
            iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
            e_bins=self.e_bins,
            factor=val_factor**2,
            integral_title="Integral contribution to relative uncertainy² (covariances included)",
            profile_title="Contribution to relative uncertainy² (covariances included)",
            integral_yaxis_title=f"Unc² ({unit_str}²) (covariances included)",
            profile_yaxis_title=f"Unc² ({unit_str}²) (covariances included)",
        )

        trace_cov_integrals, trace_matrix_profiles, trace_matrix_profiles_cov = (
            build_interactive_covariance_figures(
                cov_mat=self._Uncertainty__cov_mat,
                iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                e_bins=self.e_bins,
                integral_title="Variances-covariances matrix (group-wise integrals - covariances included)",
                profile_title="Variances-covariances matrix (diagonal elements)",
                covariance_profile_title="Variances-covariances matrix (covariances included)",
                integral_yaxis_title="Unc(%)² (group-wise integral - covariances included)",
                profile_yaxis_title="Unc(%)²",
                covariance_profile_yaxis_title="Unc(%)² (covariances included)",
            )
        )

        case_iso = [iso for iso, reac in self.appl_case.iso_reac_list if reac != 1]
        case_reac = [reac for iso, reac in self.appl_case.iso_reac_list if reac != 1]
        case_iso_str = [convert_iso_id_to_string(iso) for iso in case_iso]
        case_reac_str = [reac_trad.get(str(reac), f"REAC_{reac}") for reac in case_reac]

        if isinstance(self.cov_data, NDCovariances):
            cov_iso_reac_list = self.cov_data.iso_reac_list
        elif isinstance(self.cov_data, Assimilation):
            cov_iso_reac_list = self.cov_data.cov_data.iso_reac_list

        cov_present = [
            True if (iso, reac) in cov_iso_reac_list else False
            for iso, reac in zip(case_iso, case_reac)
        ]
        calc_present = [
            True if (iso, reac) in self.iso_reac_list else False
            for iso, reac in zip(case_iso, case_reac)
        ]

        headers = [
            ["Isotope"],
            ["Reaction"],
            ["Iso_ID"],
            ["Reac_ID"],
            ["Covariance_data"],
            ["Used_in_calculation"],
        ]
        results = [
            case_iso_str,
            case_reac_str,
            case_iso,
            case_reac,
            cov_present,
            calc_present,
        ]
        fill_colors = [
            "white",
            "white",
            "white",
            "white",
            ["green" if p else "red" for p in cov_present],
            ["green" if p else "red" for p in calc_present],
        ]

        table_iso_reac = go.Figure(
            data=[
                go.Table(
                    header=dict(values=headers, fill_color="#809684", align="center"),
                    cells=dict(values=results, fill_color=fill_colors, align="center"),
                )
            ]
        )
        apply_interactive_report_layout(
            table_iso_reac,
            height=None,
            paper_bgcolor="rgba(255, 255, 255, 0.3)",
            margin=dict(l=20, r=20, t=20, b=20),
        )

        with open(output_html_path, "a", encoding="utf-8") as f:
            f.writelines(HTML_intro)
            f.write(text_intro)
            f.write(table_res)
            f.write(
                create_html_tabs(
                    [
                        "Application case sensitivities",
                        "Uncertainty decomposition",
                        "Covariances matrix",
                        "Isotopes and reactions",
                    ]
                )
            )

            f.write('<div id="Application case sensitivities" class="tabcontent">\n')
            f.write(
                '<section style="background:linear-gradient(#a8b0af, white)">\n'
                + "<br>\n"
            )
            f.write(
                trace_case_sensi_integrals.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write(
                trace_case_sensi_profiles.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "\n<br>\n"
            )
            f.write(
                trace_case_sensi_profiles_lethargy.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + " \n"
            )
            f.write("</section>\n")
            f.write("</div>\n")

            f.write('<div id="Uncertainty decomposition" class="tabcontent">\n')
            f.write(
                '<section style="background:linear-gradient(#d2ebbb, white)">\n'
                + "<br>\n"
            )
            f.write(
                dec_trace_integ.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write(
                dec_trace.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write("</section>\n")
            f.write("</div>\n")

            f.write('<div id="Covariances matrix" class="tabcontent">\n')
            f.write(
                '<section style="background:linear-gradient(#bcc1d4, white)">\n'
                + "<br>\n"
            )
            f.write(
                trace_cov_integrals.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write(
                trace_matrix_profiles.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write(
                trace_matrix_profiles_cov.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )

            iso_reac_to_plot = []
            for isotope in isotopes_to_detail:
                try:
                    isotope_id = convert_iso_string_to_id(isotope)
                except:
                    isotope_id = int(isotope)

                iso_reac_to_plot.extend(
                    [
                        iso_reac
                        for iso_reac in self.iso_reac_list
                        if iso_reac[0] == isotope_id
                    ]
                )

            for iso_reac_1 in iso_reac_to_plot:
                for iso_reac_2 in iso_reac_to_plot:
                    trace_cov_submat, color_scale = plot_submatrix(
                        cov_mat=self._Uncertainty__cov_mat,
                        iso_reac_list=self.iso_reac_list,
                        iso_reac_pair_to_plot=(iso_reac_1, iso_reac_2),
                        group_nb=self.group_nb,
                        title="Prior var-covar submatrix",
                    )

                    if trace_cov_submat != None:
                        apply_interactive_report_layout(trace_cov_submat)
                        f.write(
                            trace_cov_submat.to_html(
                                full_html=False, include_plotlyjs=plotlyjs_fig_include
                            )
                            + "<br>\n"
                        )

            f.write("</section>\n")
            f.write("</div>\n")

            f.write('<div id="Isotopes and reactions" class="tabcontent">\n')
            f.write(
                '<section style="background:linear-gradient(#809684, white)">\n'
                + "<br>\n"
            )
            f.write(
                '<h2 style="text-align: center;">Isotopes and reactions in application case :</h2>'
            )
            f.write(
                table_iso_reac.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write("</section>\n")
            f.write("</div>\n")

            f.writelines(HTML_end)
