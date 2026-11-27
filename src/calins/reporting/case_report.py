"""HTML report of a sensitivity case."""

from .._logging import log_exec
from ..core.alignment import make_sensi_vectors
from ..plotting.helpers import (
    build_interactive_sensitivity_figures,
    build_lethargy_vector,
    resolve_plotting_unit,
    validate_html_output_path,
)
from .html import (
    LOGO_PATH,
    HTML_end,
    create_html_table,
    create_html_tabs,
    offline_control,
    pkg_fullname,
)

__all__ = [
    "CaseReportMixin",
]


class CaseReportMixin:
    """HTML report of a :class:`~calins.case.Case`."""

    @log_exec()
    def export_to_html(self, output_html_path: str, plotting_unit="pcm", show=False):
        """
        Exports the sensitivity data for the case to an HTML file with interactive plots.

        Parameters
        -----------
        output_html_path : str
            [Required] Path to save the output HTML file.
        plotting_unit : str, optional
            Unit for the sensitivity coefficients when plotted. Can be "relative" or "pcm". Defaults to "relative".
        show : bool, optional
            Flag to display the plot (if possible).
        """
        output_html_path = validate_html_output_path(output_html_path)
        HTML_intro, plotlyjs_fig_include = offline_control()
        val_factor, unit_str = resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        # --------------------------------
        logo_path = LOGO_PATH
        text_intro = ""
        text_intro += f'<div style="display:flex; align-items:center; justify-content:center; gap:20px;"><img src="{logo_path}" width="110" height="110"></div>'
        text_intro += f"<h3><center>{pkg_fullname}</center></h3>"
        text_intro += f"<h3>Application case : {self.casename}</h3>"

        # --------------------------------
        headers = [
            "Calculated response of application case",
            "Energy groups number",
        ]
        headers = ["<b>" + h + ":</b>" for h in headers]

        results = [
            f"{self.resp_calc} +/- {self.sigma_resp_calc}",
            self.group_nb,
        ]

        table_res = create_html_table(headers=[], lines=[headers, results])

        [case_vec], iso_reac_list = make_sensi_vectors(cases_list=[self])
        case_vec_per_unit_lethargy = build_lethargy_vector(
            reference_iso_reac_list=iso_reac_list,
            group_nb=self.group_nb,
            getter=self.get_normalized_lethargy_sensitivity,
        )

        trace_sensi_integrals, trace_sensi_profiles, trace_sensi_profiles_lethargy = (
            build_interactive_sensitivity_figures(
                vector=case_vec,
                lethargy_vector=case_vec_per_unit_lethargy,
                iso_reac_list=iso_reac_list,
                group_nb=self.group_nb,
                e_bins=self.e_bins,
                factor=val_factor,
                unit_str=unit_str,
            )
        )

        if show:
            for fig in (
                trace_sensi_integrals,
                trace_sensi_profiles,
                trace_sensi_profiles_lethargy,
            ):
                fig.show()

        with open(output_html_path, "a", encoding="utf-8") as f:

            f.writelines(HTML_intro)
            f.write(text_intro)
            f.write(table_res)
            f.write(create_html_tabs(["Application case sensitivities"]))

            f.write('<div id="Application case sensitivities" class="tabcontent">\n')
            f.write(
                '<section style="background:linear-gradient(#a8b0af, white)">\n'
                + "<br>\n"
            )
            f.write(
                trace_sensi_integrals.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            f.write(
                trace_sensi_profiles.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "\n<br>\n"
            )
            f.write(
                trace_sensi_profiles_lethargy.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + " \n"
            )
            f.write("</section>\n")
            f.write("</div>\n")

            f.writelines(HTML_end)
