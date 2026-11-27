import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.stats import norm, nct, shapiro, t as t_dist, f as f_dist, chi2 as chi2_dist
from scipy.optimize import brentq
from math import erf as math_erf
from tabulate import tabulate
import os, copy, re
import plotly.offline as po
import plotly.graph_objects as go
import plotly.express as px
import matplotlib.pyplot as plt
from pathlib import Path
from math import ceil, sqrt
from importlib.metadata import version

from . import methods, errors, plots
from . import class_plot_helpers as cph
from .logs import log_exec, warn, write_and_print
from .version import __version__

__all__ = ["Case", "NDCovariances", "Assimilation", "Uncertainty", "Bias"]

HTML_intro, HTML_tab, HTML_end = (
    plots.HTML_intro.copy(),
    plots.HTML_tab.copy(),
    plots.HTML_end.copy(),
)

OFFLINE_EXPORT = False
OFFLINE_CONTROL = False
plotlyjs_fig_include = "cdn"

block_margin = 20


__pkg_name__ = methods.__package__.split(".")[0]

pkg_fullname = f"{__pkg_name__} v. {__version__}"


def offline_control():
    """Synchronise the HTML header and the plotly.js inclusion mode with OFFLINE_EXPORT."""
    global OFFLINE_CONTROL
    global plotlyjs_fig_include
    global HTML_intro
    if OFFLINE_EXPORT:
        if not OFFLINE_CONTROL:
            plotly_js = "<script type='text/javascript'>\n"
            plotly_js += po.get_plotlyjs() + "\n"
            plotly_js += "</script>\n"
            HTML_intro = [
                line + plotly_js if re.search("<head>", line) else line
                for line in plots.HTML_intro
            ]
            OFFLINE_CONTROL = True
        plotlyjs_fig_include = False
    else:
        HTML_intro = plots.HTML_intro.copy()
        OFFLINE_CONTROL = False
        plotlyjs_fig_include = "cdn"

    return None


def _inv_spd(mat):
    """Inverse of a symmetric positive-definite matrix through its Cholesky decomposition."""
    try:
        L_inv = np.linalg.inv(np.linalg.cholesky(mat))
    except np.linalg.LinAlgError as e:
        msg = "The covariance data you chose lead to a non-invertible (or non positive-definite) matrix. The assimilation process is not possible."
        write_and_print(f"ERROR : {msg}")
        raise errors.CalinsError(msg) from e
    return L_inv.T @ L_inv


class Case:
    """
    A class to represent a case for sensitivity analysis.

    Attributes
    -----------
    sdf_path : str
        Path to the SDF file.
    casename : str
        Name of the case.
    resp_calc : float
        Calculated response. Read from SDF file if not provided (if possible).
    sigma_resp_calc : float
        Uncertainty in the calculated response. Read from SDF file if not provided (if possible).
    resp_expe : float
        Experimental response. Read from SDF file if not provided (if possible).
    sigma_resp_expe : float
        Uncertainty in the experimental response. Read from SDF file if not provided (if possible).
    sensitivities : DataFrame
        Sensitivity data (containing standard deviations if the argument std is activated). Output of the function format_sensi_to_dataframe().
    group_nb : int
        Number of energy groups.
    e_bins : list
        Energy bins.
    iso_reac_list : list
        List of isotope-reaction pairs.
    iso_list : list
        List of isotopes present in the case.
    reac_list : list
        List of reactions present in the case.

    Methods
    --------
    export_to_html(output_html_path: str, plotting_unit="pcm", show=False):
        Exports the sensitivity data for the case to an HTML file with interactive plots.
    plot_profiles(output_path: str, per_unit_lethargy=True, plotting_unit="relative", format="png", iso_reac_list=[], iso_list=None, traces_colors=[], dashed_traces=[], title=None, yaxis_title=None, xaxis_title=None, height=600, width=1100, show=False):
        Exports static sensitivity profile plots for selected isotope-reaction pairs.
    plot_integrals(output_path: str, plotting_unit="relative", format="png", iso_reac_list=[], iso_list=None, reac_list=None, nb_top_iso_reac=20, title=None, yaxis_title=None, xaxis_title=None, height=600, width=1100, show=False):
        Exports static integral sensitivity plots for selected or top-contributing isotope-reaction pairs.
    condense_sensi(output_ebins: list):
        Condenses the sensitivity coefficients and std to a specified energy binning (if compatible).
    create_sdf(output_sdf_path="", header=""):
        Creates an SDF file from the parsed, and/or condensed sensitivity coefficients.
    get_sensitivity_values(isotope, reaction):
        Retrieves sensitivity values for a given isotope and reaction.
    get_integral_sensitivity_value(isotope, reaction, absolute_value=False):
        Retrieves the integral sensitivity value for a given isotope and reaction.
    get_normalized_lethargy_sensitivity(isotope, reaction):
        Returns the normalized lethargy sensitivity for a given isotope and reaction.
    filter_energy_bins(energy_region):
        Filters energy bins based on the specified energy region.
    get_filtered_sensitivity_by_energy_region(isotope, reaction, energy_region, normalize_lethargy):
        Filters sensitivity values for a given isotope and reaction based on the specified energy region.
    """

    @log_exec()
    def __init__(
        self,
        sdf_path,
        resp_calc=None,
        sigma_resp_calc=None,
        resp_expe=None,
        sigma_resp_expe=None,
        filter_min_ratio_sensi_abs=0.0,
        occurrences_rule="sum",
        mcnp=False,
        std=False,
    ) -> None:
        """
        Initializes the Case object.

        Parameters
        -----------
        sdf_path : str
            [Required] Path to the SDF file.
        resp_calc : float, optional
            Calculated response. Read from SDF file if not provided (if possible).
        sigma_resp_calc : float, optional
            Uncertainty in the calculated response. Read from SDF file if not provided (if possible).
        resp_expe : float, optional
            Experimental response. Read from SDF file if not provided (if possible).
        sigma_resp_expe : float, optional
            Uncertainty in the experimental response. Read from SDF file if not provided (if possible).
        filter_min_ratio_sensi_abs : float, optional
            Minimum ratio of the absolute sensitivity integral (for one isotope-reaction pair) to the sum of all absolute sensitivities. The default is 0.0.
        occurences_rule : str, optional
            Rule for handling occurrences of same isotope-reaction in one SDf file. Either "first", "last" or "sum", to chosse which one to consider. Defaults to "sum".
        mcnp : bool, optional
            Flag to be activated when parsing MCNP format of SDF file.
        std : bool, optional
            Flag to be activated for parsing standard deviations of sensitivity coefficients.
        """
        self.sdf_path = sdf_path
        self.casename = os.path.basename(sdf_path)
        self.resp_calc = resp_calc
        self.sigma_resp_calc = sigma_resp_calc
        self.resp_expe = resp_expe
        self.sigma_resp_expe = sigma_resp_expe

        self._sensitivities = methods.format_sensi_to_dataframe(
            input_sdf_path=sdf_path,
            filter_min_ratio_sensi_abs=filter_min_ratio_sensi_abs,
            occurrences_rule=occurrences_rule,
            mcnp=mcnp,
            std=std,
        )

        self.read_group_number()
        if self.group_nb != len(self.sensitivities["SENSI"][0]):
            raise errors.DimError(
                f"The energy group number in the header of the sdf files is not equal to the first iso-reac sensitivity vector length - Check your sdf file : {self.casename}"
            )

        self.read_energy_bins()

        self._iso_reac_list = [
            (iso, reac)
            for (iso, reac) in zip(
                self.sensitivities["ISO"].to_list(),
                self.sensitivities["REAC"].to_list(),
            )
        ]
        self._iso_list = list(set(v[0] for v in self._iso_reac_list))
        self._reac_list = list(set(v[1] for v in self._iso_reac_list))

        if self.resp_calc == None or self.sigma_resp_calc == None:

            self.read_resp_calc()

        if self.resp_expe == None or self.sigma_resp_expe == None:

            self.read_resp_expe()

    @property
    def sensitivities(self):
        return self._sensitivities

    @sensitivities.setter
    def sensitivities(self, new_sensi_df):
        self._sensitivities = new_sensi_df
        self.iso_reac_list = [
            (iso, reac)
            for (iso, reac) in zip(
                self.sensitivities["ISO"].to_list(),
                self.sensitivities["REAC"].to_list(),
            )
        ]

    @property
    def iso_reac_list(self):
        return self._iso_reac_list

    @iso_reac_list.setter
    def iso_reac_list(self, value):
        self._iso_reac_list = value
        self._iso_list = list(set(v[0] for v in value))
        self._reac_list = list(set(v[1] for v in value))

    @property
    def iso_list(self):
        return self._iso_list

    @property
    def reac_list(self):
        return self._reac_list

    def read_group_number(self):
        with open(self.sdf_path, "r") as f:
            lines_sensi = f.readlines()

        for i, line in enumerate(lines_sensi):
            if re.search("number of neutron groups", line):
                self.group_nb = int(line.split()[0])
                break

            if i > 50:
                raise errors.EmptyParsingError(
                    f'The energy groups number is not written before the first 50 lines of your sdf file - Check your sdf file : {self.casename} - Has to be written before the sentence "number of neutron groups"'
                )

    def read_energy_bins(self):
        with open(self.sdf_path, "r") as f:
            lines_sensi = f.readlines()

        for i, line in enumerate(lines_sensi):
            if re.search("energy boundaries", line):
                self.e_bins = [
                    float(x)
                    for x in "".join(
                        lines_sensi[i + 1 : i + 1 + ceil((self.group_nb + 1) / 5)]
                    ).split()
                ]
                break

            if i > 500:
                raise errors.EmptyParsingError(
                    f"The energy bins are not written before the first 500 lines of your sdf file - Check your sdf file : {self.casename}"
                )

    def read_resp_calc(self):
        with open(self.sdf_path, "r") as f:
            lines_sensi = f.readlines()

        try:
            if lines_sensi[3].split()[1] == "+/-":
                self.resp_calc = float(lines_sensi[3].split()[0])
                self.sigma_resp_calc = float(lines_sensi[3].split()[2])
            elif re.search(" from the forward case", lines_sensi[3]):
                self.resp_calc = float(lines_sensi[3].split()[0])
                self.sigma_resp_calc = 0

            if (
                self.resp_calc > 2
                or self.resp_calc < 0
                or self.sigma_resp_calc > 2
                or self.sigma_resp_calc < 0
            ):
                raise errors.EmptyParsingError(
                    f"The sdf case file {self.casename} doesn't have the right format for calculated response value \n\
                    The format should be on line 4 as : [resp calc] +/- [sigma resp calc] [...] [response type] from the forward case"
                )
        except:
            warn(
                f"No calculated response was extracted from the file {self.sdf_path}.",
                bypass_verbose=True,
            )
            None

    def read_resp_expe(self):
        with open(self.sdf_path, "r") as f:
            lines_sensi = f.readlines()

        try:
            if re.search(" expe :", lines_sensi[0]):
                self.resp_expe = float(lines_sensi[0].split()[-3])
                self.sigma_resp_expe = float(lines_sensi[0].split()[-1])
            elif len(lines_sensi[3].split()) in [5, 10]:
                self.resp_expe = float(lines_sensi[3].split()[3])
                self.sigma_resp_expe = float(lines_sensi[3].split()[4])

            if (
                self.resp_expe > 2
                or self.resp_expe < 0
                or self.sigma_resp_expe > 2
                or self.sigma_resp_expe < 0
            ):
                raise errors.EmptyParsingError(
                    f"The sdf case file {self.casename} doesn't have the right format for experimental response value \n\
                    The format should be on line 1 as : [response type] expe : [resp expe] +/- [sigma response]"
                )
        except:
            warn(
                f"No experimental response was extracted from the file {self.sdf_path}.",
                bypass_verbose=True,
            )
            None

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
        output_html_path = cph.validate_html_output_path(output_html_path)
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        # --------------------------------
        logo_path = os.path.join(
            os.path.dirname(__file__), "html_outputfile", "Logo.PNG"
        )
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

        table_res = plots.create_html_table(headers=[], lines=[headers, results])

        [case_vec], iso_reac_list = methods.make_sensi_vectors(cases_list=[self])
        case_vec_per_unit_lethargy = cph.build_lethargy_vector(
            reference_iso_reac_list=iso_reac_list,
            group_nb=self.group_nb,
            getter=self.get_normalized_lethargy_sensitivity,
        )

        trace_sensi_integrals, trace_sensi_profiles, trace_sensi_profiles_lethargy = (
            cph.build_interactive_sensitivity_figures(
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

            offline_control()
            f.writelines(HTML_intro)
            f.write(text_intro)
            f.write(table_res)
            f.write(plots.create_html_tabs(["Application case sensitivities"]))

            f.write('<div id="Application case sensitivities" class="tabcontent">\n')
            f.write(
                f'<section style="background:linear-gradient(#a8b0af, white)">\n'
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

    @log_exec()
    def plot_profiles(
        self,
        output_path: str,
        per_unit_lethargy=True,
        plotting_unit="relative",
        format="png",
        iso_reac_list=[],
        iso_list=None,
        traces_colors=[],
        dashed_traces=[],
        title=None,
        yaxis_title=None,
        xaxis_title=None,
        height=600,
        width=1100,
        show=False,
    ):
        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        final_iso_reac_list, normalized_input_iso_reac_list = (
            cph.normalize_filter_iso_reac_list(
                reference_iso_reac_list=self.iso_reac_list,
                iso_reac_list=iso_reac_list,
                iso_list=iso_list,
                require_target=True,
            )
        )

        traces_colors, dashed_traces = cph.align_trace_styles(
            final_iso_reac_list=final_iso_reac_list,
            requested_iso_reac_list=normalized_input_iso_reac_list,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
        )

        case_vec = []
        for iso, reac in final_iso_reac_list:
            if not per_unit_lethargy:
                sub_vec = self.get_sensitivity_values(iso, reac)
            else:
                sub_vec = self.get_normalized_lethargy_sensitivity(iso, reac)
            case_vec += sub_vec

        if not per_unit_lethargy:
            title = title if title else "Energy-dependent Sensitivity Profiles"
            yaxis_title = (
                yaxis_title if yaxis_title else f"Sensitivity ({unit_str}/%[ND])"
            )
        else:
            title = (
                title
                if title
                else "Energy-dependent Sensitivity Profiles (per unit lethargy)"
            )
            yaxis_title = (
                yaxis_title
                if yaxis_title
                else f"Sensitivity ({unit_str}/%[ND] per unit lethargy)"
            )

        fig = plots.plot_profiles_per_iso_reac(
            vector=case_vec,
            iso_reac_list=final_iso_reac_list,
            e_bins=self.e_bins,
            factor=val_factor,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
            title=title,
            xaxis_title=xaxis_title,
            yaxis_title=yaxis_title,
        )

        return cph.export_static_plotly_figure(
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
        iso_reac_list=[],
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

        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        if nb_top_iso_reac is not None and (
            not isinstance(nb_top_iso_reac, int) or nb_top_iso_reac <= 0
        ):
            raise errors.UserInputError(
                "nb_top_iso_reac must be a strictly positive integer or None"
            )

        if reac_list in [None, []]:
            reac_list = [int(x) for x in methods.reac_trad.keys() if x != "1"]

        final_iso_reac_list, _ = cph.normalize_filter_iso_reac_list(
            reference_iso_reac_list=self.iso_reac_list,
            iso_reac_list=iso_reac_list,
            iso_list=iso_list,
            reac_list=reac_list,
            default_to_all=True,
        )

        if iso_reac_list in [None, []] and iso_list in [None, []]:
            final_iso_reac_list = sorted(
                final_iso_reac_list,
                key=lambda pair: abs(
                    self.get_integral_sensitivity_value(
                        pair[0], pair[1], absolute_value=True
                    )
                ),
                reverse=True,
            )[:nb_top_iso_reac]

        case_vec = []
        for iso, reac in final_iso_reac_list:
            case_vec += self.get_sensitivity_values(iso, reac)

        fig = plots.plot_integrals_per_iso_reac(
            vector=case_vec,
            iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
            factor=val_factor,
            title=title if title else "Integral Sensitivity Profiles",
            yaxis_title=(
                yaxis_title
                if yaxis_title
                else f"Sensitivity ({unit_str}/%[ND] - group-wise integral)"
            ),
        )

        return cph.export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )

    @log_exec()
    def condense_sensi(self, output_ebins: list):
        """
        Condenses the sensitivity coefficients and std to a specified energy binning (if compatible).

        Parameters
        -----------
        output_ebins : list
            List of energy bins to condense the sensitivities to.

        """

        energy_bins = self.e_bins
        for o_ebin in output_ebins:
            try:
                bound = energy_bins.index(o_ebin)
                found = True
            except:
                found = False
                for i, ebin in enumerate(energy_bins):
                    if abs(o_ebin - ebin) / o_ebin < 0.0001:
                        found = True
                        warn(
                            f"The ouput energy binning for condensation have a binning that is (<)0.01% different from input binning : input {ebin}, ouput {o_ebin}"
                        )
                        break
            if not found:
                raise errors.UserInputError(
                    f"The two energy binings are not compatibles for compression\n\
                    Output ebin {o_ebin} not in input ebins {energy_bins}"
                )

        pass_line = 0

        for i, row in self.sensitivities.iterrows():
            sensis = row["SENSI"]
            self.sensitivities.at[i, "SENSI"] = methods.condense_binning(
                sensis, i_ebins=energy_bins, o_ebins=output_ebins
            )

        self.e_bins = output_ebins
        self.group_nb = len(output_ebins) - 1

    def create_sdf(self, output_sdf_path="", header=""):
        """
        Creates an SDF file from the parsed, and/or condensed sensitivity coefficients.

        Parameters
        -----------
        output_sdf_path : str, optional
            Path to save the output SDF file.
        header : str, optional
            Header for the SDF file.
        """
        title = os.path.basename(self.sdf_path) + " - " + header

        sensi_nuclide = {}

        keff, keff_std = self.resp_calc, self.sigma_resp_calc

        input_energy_bins = self.e_bins

        input_energy_bins = sorted(input_energy_bins, reverse=True)
        input_energy_bins = ["{:.6E}".format(j) for j in input_energy_bins]

        for i, row in self.sensitivities.iterrows():

            iso = row["ISO"]

            reac = row["REAC"]

            means = row["SENSI"]
            stds = [0.0 for i in range(len(means))]

            integral = np.sum(means)
            integral_std = 0

            integral_abs = np.sum(np.abs(means))
            if integral > 0:
                integral_oppose = np.sum([m for m in means if m < 0])
                sigma_oppose = np.sqrt(
                    np.sum([stds[i] ** 2 for i in range(len(means)) if means[i] < 0])
                )
            elif integral < 0:
                integral_oppose = np.sum([m for m in means if m > 0])
                sigma_oppose = np.sqrt(
                    np.sum([stds[i] ** 2 for i in range(len(means)) if means[i] > 0])
                )
            else:
                integral_oppose = 0
                sigma_oppose = 0

            means = ["{:.6E}".format(j) for j in means]
            stds = ["{:.6E}".format(j) for j in stds]
            integral = "{:.6E}".format(integral)
            integral_std = "{:.6E}".format(integral_std)
            integral_abs = "{:.6E}".format(integral_abs)
            integral_oppose = "{:.6E}".format(integral_oppose)
            sigma_oppose = "{:.6E}".format(sigma_oppose)

            sensi_nuclide[f"{iso} {reac}"] = {
                "means": means,
                "stds": stds,
                "integral": integral,
                "integral_std": integral_std,
                "integral_abs": integral_abs,
                "integral_oppose": integral_oppose,
                "sigma_oppose": sigma_oppose,
            }

        # CONSTRUCTION OF SDF TEXT
        # INTRO
        text = f"{title} - {self.group_nb}gr{', keff expe : ' + str(self.resp_expe) + ' +/- ' + str(self.sigma_resp_expe) if self.resp_expe is not None else ''}\n"
        text += f"       {self.group_nb:3} number of neutron groups\n"
        text += f"       {len(sensi_nuclide):3}   number of sensitivity profiles         {len(sensi_nuclide):3} are region integrated\n"
        text += f"  {keff:.6f} +/-   {keff_std:.6f} k-eff from the forward case\n"
        text += "energy boundaries:\n"

        # ENERGY BINS
        for idx, energy in enumerate(input_energy_bins):
            if idx > 0 and idx % 5 == 0:
                text += "\n"
            text += f"{energy: >14}"
        text += "\n"

        # SENSIBILITIES and STDS
        for iso_reac, sensi_nuclide in sensi_nuclide.items():
            iso_idx = iso_reac.split()[0]
            reac_idx = iso_reac.split()[1]
            iso_trad_str = methods.convert_iso_id_to_string(iso_idx).lower()
            reac_trad_str = methods.reac_trad.get(
                str(int(reac_idx)), f"REAC_{int(reac_idx)}"
            ).lower()
            integral_abs = sensi_nuclide["means"]

            text += (
                f"{iso_trad_str: <13}{reac_trad_str: <17}{iso_idx: >5}{reac_idx: >7}\n"
            )
            text += "      0      0\n"
            text += "  0.000000E+00  0.000000E+00      0      0\n"
            text += f"{sensi_nuclide['integral']: >14}{sensi_nuclide['integral_std']: >14}{sensi_nuclide['integral_abs']: >14}{sensi_nuclide['integral_oppose']: >14}{sensi_nuclide['sigma_oppose']: >14}\n"

            for idx, sensi in enumerate(sensi_nuclide["means"]):
                if idx > 0 and idx % 5 == 0:
                    text += "\n"
                text += f"{sensi: >14}"
            text += "\n"

            for idx, std in enumerate(sensi_nuclide["stds"]):
                if idx > 0 and idx % 5 == 0:
                    text += "\n"
                text += f"{std: >14}"
            text += "\n"

        if output_sdf_path == "":
            output_sdf_path = self.sdf_path + f".condensed-{self.group_nb}g.sdf"
        with open(output_sdf_path, "w+") as f:
            f.write(text)

    def get_sensitivity_values(self, isotope, reaction):
        """
        Retrieve sensitivity values for a given isotope and reaction.

        Parameters
        ----------
        isotope : str or int
            The isotope of interest, either as a string (e.g., 'U235') or as an integer ID.
        reaction : int
            The reaction type ID.

        Returns
        -------
        list
            A list of sensitivity values for the specified isotope and reaction.
        """

        if isinstance(isotope, str):
            isotope = methods.convert_iso_string_to_id(isotope)
        elif not isinstance(isotope, int):
            raise errors.UserInputError(
                f"isotope must be a str or an int and was provided as {type(isotope).__name__}"
            )

        if not isinstance(reaction, int):
            raise errors.UserInputError(
                f"reaction must be an int, but was provided as {type(reaction).__name__}"
            )

        try:
            df = self.sensitivities
            filtered_df = df[(df["ISO"] == isotope) & (df["REAC"] == reaction)]
            sensi_values = filtered_df["SENSI"].values[0]
        except:
            raise errors.MissingDataError(
                f"Couldn't find any data for isotope {isotope} and reaction {reaction}"
            )

        return sensi_values

    def get_integral_sensitivity_value(self, isotope, reaction, absolute_value=False):
        """
        Retrieve the integral sensitivity value for a given isotope and reaction.

        Parameters
        ----------
        isotope : str or int
            The isotope of interest, either as a string (e.g., 'U235') or as an integer ID.
        reaction : int
            The reaction type ID.
        absolute_value : bool
            boolean to recover absolute integral sensitivity value

        Returns
        -------
        list
            An integral sensitivity value for the specified isotope and reaction.
        """

        if isinstance(isotope, str):
            isotope = methods.convert_iso_string_to_id(isotope)
        elif not isinstance(isotope, int):
            raise errors.UserInputError(
                f"isotope must be a str or an int and was provided as {type(isotope).__name__}"
            )

        if not isinstance(reaction, int):
            raise errors.UserInputError(
                f"reaction must be an int, but was provided as {type(reaction).__name__}"
            )

        try:
            df = self.sensitivities
            filtered_df = df[(df["ISO"] == isotope) & (df["REAC"] == reaction)]
            if not absolute_value:
                sensi_value = filtered_df["SENSI_INTEGRAL"].values[0]
            else:
                sensi_value = filtered_df["SENSI_INTEGRAL_ABS"].values[0]
        except:
            raise errors.MissingDataError(
                f"Couldn't find any data for isotope {isotope} and reaction {reaction}"
            )
        return sensi_value

    def get_normalized_lethargy_sensitivity(self, isotope, reaction):
        """
        Return the normalized lethargy sensitivity for a given isotope and reaction.

        Parameters
        -----------
        isotope : str or int
            The isotope identifier, which can be either a string (e.g., "U235") or an integer (e.g., 92235).
            If a string is provided, it will be converted to the corresponding integer ID.

        reaction : int
            The reaction identifier as an integer.

        Returns
        --------
        list
            A list of normalized lethargy sensitivity values.
        """

        if isinstance(isotope, str):
            isotope = methods.convert_iso_string_to_id(isotope)
        elif not isinstance(isotope, int):
            raise errors.UserInputError(
                f"isotope must be a str or an int and was provided as {type(isotope).__name__}"
            )

        if not isinstance(reaction, int):
            raise errors.UserInputError(
                f"reaction must be an int, but was provided as {type(reaction).__name__}"
            )

        sensi_values = self.get_sensitivity_values(isotope, reaction)
        lethargy_widths = np.diff(np.log(self.e_bins))

        if len(sensi_values) != len(lethargy_widths):
            raise errors.DimError(
                "The length of sensi_values and lethargy_widths do not match."
            )

        # Using the absolute value of lethargy widths to avoid division by negative values (in case of decreasing binning)
        normalized_lethargy_sensi_values = sensi_values / np.abs(lethargy_widths)

        return list(normalized_lethargy_sensi_values)

    def filter_energy_bins(self, energy_region):
        """
        Filter energy bins based on the specified energy region.

        Parameters
        -----------
        energy_region : str or list
            If str, should be one of 'thermal', 'epithermal', 'fast' or 'all', which correspond
            to predefined energy bounds (in eV):
                - 'thermal': (0.625, float('-inf'))
                - 'epithermal': (1e5, 0.625)
                - 'fast': (float('-inf'), 1e5)
                - 'all' : (float('inf'), float('-inf'))
            If list, should contain two numerical values representing the energy bounds [Emax, Emin] in eV.

        Returns
        --------
        list of int
            Indices of the energy bins that fall within the specified energy region.

        list of float
            Energy bin values that fall within the specified energy region.
        """

        standard_bounds = {
            "thermal": (0.625, float("-inf")),
            "epithermal": (1e5, 0.625),
            "fast": (float("inf"), 1e5),
            "all": (float("inf"), float("-inf")),
        }

        if isinstance(energy_region, str):
            try:
                boundaries = standard_bounds[energy_region]
            except KeyError:
                raise errors.UserInputError(
                    "Invalid energy_region. Must be 'thermal', 'epithermal', 'fast' or 'all'."
                )
        elif isinstance(energy_region, list) and len(energy_region) == 2:
            boundaries = energy_region
        else:
            raise errors.UserInputError(
                "energy_region must be a str ('thermal', 'epithermal', 'fast' or 'all') or a list of two values [Emax, Emin]"
            )

        max_energy, min_energy = boundaries

        if min_energy >= max_energy:
            raise errors.UserInputError("Emax should be greater than Emin")

        filtered_indices = [
            i
            for i, e in enumerate(self.e_bins)
            if (min_energy is None or e >= min_energy)
            and (max_energy is None or e <= max_energy)
        ]
        filtered_ebins = [self.e_bins[i] for i in filtered_indices]

        return filtered_indices, filtered_ebins

    def get_filtered_sensitivity_by_energy_region(
        self, isotope, reaction, energy_region, normalize_lethargy
    ):
        """
        Filters sensitivity values for a given isotope and reaction based on the specified energy region.

        Parameters
        ----------
        isotope : str or int
            The isotope identifier, which can be a string or an integer.
        reaction : int
            The reaction identifier, provided as an integer.
        energy_region : str
            The energy region to filter the sensitivity values.
        normalize_lethargy : bool
            Flag to indicate whether to use lethargy-normalized sensitivity values.

        Returns
        -------
        list
            A list of filtered sensitivity values corresponding to the specified energy region.
        """
        indices, ebins = self.filter_energy_bins(energy_region)
        sensi_values = (
            self.get_normalized_lethargy_sensitivity(isotope, reaction)
            if normalize_lethargy
            else self.get_sensitivity_values(isotope, reaction)
        )
        filtered_sensi_values = [
            sensi_values[index] for index in indices if index != indices[-1]
        ]

        return filtered_sensi_values


class NDCovariances:
    """
    A class to handle nuclear data covariance matrices from various file formats.

    Attributes
    -----------
    input_path : str
        Path to the covariance file.
    format : str
        Format of the covariance file (coverx, coverx_text, comac, gendf, xlsx).
    cov_dataf : pd.DataFrame
        Covariance data in DataFrame format.
    e_bins : list
        Energy bins boundaries.
    group_nb : int
        Number of energy groups.
    header : str
        Header information from the covariance file.
    iso_reac_list : list of tuples
        List of (isotope_ID, reaction_ID) pairs present in the covariance data.
    iso_list : list
        List of isotopes present in the covariance data.
    reac_list : list
        List of reactions present in the covariance data.

    Methods
    --------
    write_xlsx(output_path):
        Writes the covariance data to an Excel file.
    write_txt(output_path, header):
        Writes the covariance data to a text file in COVERX format.
    plot_specific(iso_reac_horizontal: tuple, iso_reac_vertical: tuple, output_path: str, format="png", title=None, show=False, dpi=300):
        Exports a static plot of a specific auto- or cross-covariance block.
    """

    @log_exec()
    def __init__(self, input_path: str, format: str = "auto"):
        """
        Initializes the NDCovariances object.

        Parameters
        -----------
        input_path : str
            [Required] Path to the covariance file.
        format : str
            Format of the covariance file. Can be "auto", "coverx", "coverx_old", "coverx_text", "comac", "gendf", or "xlsx".
            Defaults to "auto".
            "coverx_old" indicates if the binary file has integers and floats in big-endian format. Can be useful for old COVERX files like the 44 energy groups covariances.
            The "xlsx" format allows re-importing Excel files previously exported with write_xlsx().
            String representations of lists in the Excel file are automatically converted back to lists of floats.
        """
        self.input_path = input_path
        self.format = format.lower()

        if self.format == "auto":
            self.format = self._detect_format()
            write_and_print(
                f"Format of ND covariances file {input_path} detected as {self.format}."
            )
        if self.format == "coverx":
            self._cov_dataf, self._e_bins, self.group_nb, self.header = (
                methods.format_scale_binary_to_dataframe(input_path)
            )
        elif self.format == "coverx_old":
            self._cov_dataf, self._e_bins, self.group_nb, self.header = (
                methods.format_scale_binary_to_dataframe(input_path, big_endian=True)
            )
        elif self.format in ["coverx_text", "coverx_txt"]:
            self._cov_dataf, self._e_bins, self.group_nb, self.header = (
                methods.format_scale_txt_to_dataframe(input_path)
            )
        elif self.format == "comac":
            self._cov_dataf, self._e_bins, self.group_nb, self.header = (
                methods.format_comac_to_dataframe(input_path)
            )
        elif self.format == "gendf":
            self._cov_dataf, self._e_bins, self.group_nb, self.header = (
                methods.format_gendf_to_dataframe(input_path)
            )
        elif self.format == "xlsx":
            self._cov_dataf, self._e_bins, self.group_nb, self.header = (
                methods.format_xlsx_to_dataframe(input_path)
            )
        elif self.format == "tendl":
            raise errors.UserInputError("TENDL format is not yet implemented.")
        else:
            raise errors.UserInputError(
                f"Format must be either 'coverx', 'coverx_old', 'coverx_txt', 'comac', 'gendf', or 'xlsx', but was provided as {format}"
            )

        cov_dataf = self._cov_dataf

        # Extract list of (isotope, reaction) pairs present in covariance data
        iso_reac_cov_H = cov_dataf.apply(
            lambda x: (x["ISO_H"], x["REAC_H"]), axis=1
        ).to_list()
        iso_reac_cov_V = cov_dataf.apply(
            lambda x: (x["ISO_V"], x["REAC_V"]), axis=1
        ).to_list()
        all_iso_reac = list(set(iso_reac_cov_H) | set(iso_reac_cov_V))
        # Filter out energy bins entries (0, 0)
        self._iso_reac_list = [
            (iso, reac) for iso, reac in all_iso_reac if not (iso == 0)
        ]
        self._iso_list = list(set(v[0] for v in self._iso_reac_list))
        self._reac_list = list(set(v[1] for v in self._iso_reac_list))

    @property
    def cov_dataf(self):
        return self._cov_dataf

    @cov_dataf.setter
    def cov_dataf(self, new_cov_dataf):
        self._cov_dataf = new_cov_dataf

        iso_reac_cov_H = self._cov_dataf.apply(
            lambda x: (x["ISO_H"], x["REAC_H"]), axis=1
        ).to_list()
        iso_reac_cov_V = self._cov_dataf.apply(
            lambda x: (x["ISO_V"], x["REAC_V"]), axis=1
        ).to_list()
        all_iso_reac = list(set(iso_reac_cov_H) | set(iso_reac_cov_V))
        self.iso_reac_list = [
            (iso, reac) for iso, reac in all_iso_reac if not (iso == 0)
        ]

        e_bins_row = self._cov_dataf[
            (self._cov_dataf["ISO_H"] == 0)
            & (self._cov_dataf["REAC_H"] == 0)
            & (self._cov_dataf["ISO_V"] == 0)
            & (self._cov_dataf["REAC_V"] == 0)
        ]
        if len(e_bins_row) > 0:
            self.e_bins = e_bins_row["STD"].to_list()[0]
        else:
            None

    @property
    def e_bins(self):
        return self._e_bins

    @e_bins.setter
    def e_bins(self, new_e_bins):
        self._e_bins = new_e_bins

    @property
    def iso_reac_list(self):
        return self._iso_reac_list

    @iso_reac_list.setter
    def iso_reac_list(self, value):
        self._iso_reac_list = value
        self._iso_list = list(set(v[0] for v in value))
        self._reac_list = list(set(v[1] for v in value))

    @property
    def iso_list(self):
        return self._iso_list

    @property
    def reac_list(self):
        return self._reac_list

    def _detect_format(self) -> str:
        """
        Detects the format of the covariance file based on its content.

        Parameters
        -----------
        input_path : str
            Path to the covariance file.

        Returns
        --------
        str
            Detected format of the covariance file.
        """
        if self.input_path.endswith(".xlsx"):
            return "xlsx"
        elif "scale" in self.input_path or "SCALE" in self.input_path:
            if "txt" in self.input_path:
                return "coverx_text"
            elif "44groupcov" in self.input_path:
                return "coverx_old"
            return "coverx"
        elif "comac" in self.input_path.lower():
            return "comac"
        elif "gendf" in self.input_path.lower() or "endf" in self.input_path.lower():
            return "gendf"
        elif "tendl" in self.input_path.lower():
            return "tendl"
        else:
            raise errors.UserInputError(
                "Could not detect the format of the covariance file. Please specify the format explicitly among 'coverx', 'coverx_old', 'coverx_text', 'comac', 'gendf', or 'xlsx'."
            )

    def write_xlsx(self, output_path: str):
        """
        Writes the covariance data to an Excel file.

        The file can be re-imported later with NDCovariances(path, format='xlsx').
        String representations of lists will be automatically converted back to lists.

        Parameters
        -----------
        output_path : str
            [Required] Path to save the output Excel file.
        """
        if output_path.endswith(".xlsx"):
            self.cov_dataf.to_excel(output_path)
        elif os.path.isdir(output_path):
            self.cov_dataf.to_excel(
                os.path.join(output_path, os.path.basename(self.input_path) + ".xlsx")
            )
        else:
            self.cov_dataf.to_excel(output_path + ".xlsx")

    def write_txt(self, output_path: str, header: str = None):
        """
        Writes the covariance data to a text file in COVERX format.

        Parameters
        -----------
        output_path : str
            [Required] Path to save the output text file.
        header : str
            Header to include in the output file.
        """
        if header == None:
            header = self.header

        with open(output_path, "w") as output_file:
            output_file.write(header)

            if self.e_bins != []:
                for idx, e_bin in enumerate(self.e_bins):
                    if idx > 0 and idx % 5 == 0:
                        output_file.write("\n")
                    e_bin = "{:.7E}".format(e_bin)
                    output_file.write(f"{e_bin: >15}")
                output_file.write("\n")
            else:
                output_file.write(
                    f"The number of groups is {self.group_nb}. Covariance data file doesn't have its energy binning embeded.\n"
                )

            for idx, row in self.cov_dataf.iterrows():
                if row["ISO_H"] == 0 or row["ISO_V"] == 0:
                    continue

                output_file.write(
                    f"{row['ISO_H']: >12}{row['REAC_H']: >12}{row['ISO_V']: >12}{row['REAC_V']: >12}{'1': >12}\n"
                )

                for std_x in row["STD"]:
                    for i, std in enumerate(std_x):
                        if i > 0 and i % 5 == 0:
                            output_file.write("\n")
                        std = "{:.7E}".format(std)
                        output_file.write(f"{std: >15}")
                    output_file.write("\n")

    def get_covariance_block(
        self, iso_reac_horizontal: tuple, iso_reac_vertical: tuple
    ):
        """
        Retrieve a covariance submatrix for two isotope-reaction pairs.

        The function first searches for the block in direct orientation
        ``(H -> V)`` and, if not found, searches the transposed orientation
        ``(V -> H)`` and returns its transpose.

        Parameters
        ----------
        iso_reac_horizontal : tuple
            Horizontal isotope-reaction pair ``(ISO_H, REAC_H)``.
        iso_reac_vertical : tuple
            Vertical isotope-reaction pair ``(ISO_V, REAC_V)``.

        Returns
        -------
        np.ndarray or None
            Covariance block as a 2D array if found, else ``None``.
        """
        iso_h, reac_h = iso_reac_horizontal
        iso_v, reac_v = iso_reac_vertical

        cov_dataf = self.cov_dataf

        selected_rows = cov_dataf[
            (cov_dataf["ISO_H"] == iso_h)
            & (cov_dataf["REAC_H"] == reac_h)
            & (cov_dataf["ISO_V"] == iso_v)
            & (cov_dataf["REAC_V"] == reac_v)
        ]
        if len(selected_rows) > 0:
            return np.array(selected_rows["STD"].values[0])

        selected_rows = cov_dataf[
            (cov_dataf["ISO_H"] == iso_v)
            & (cov_dataf["REAC_H"] == reac_v)
            & (cov_dataf["ISO_V"] == iso_h)
            & (cov_dataf["REAC_V"] == reac_h)
        ]
        if len(selected_rows) > 0:
            return np.array(selected_rows["STD"].values[0]).T

        return None

    @log_exec()
    def plot_specific(
        self,
        iso_reac_horizontal: tuple,
        iso_reac_vertical: tuple,
        output_path: str,
        format="png",
        title=None,
        show=False,
        dpi=300,
    ):
        """
        Plot a specific auto- or cross-covariance block.

        Parameters
        ----------
        iso_reac_horizontal : tuple
            Horizontal isotope-reaction pair ``(ISO, REAC)``. Each item can be
            provided either as identifier (int) or recognized string.
        iso_reac_vertical : tuple
            Vertical isotope-reaction pair ``(ISO, REAC)``. Each item can be
            provided either as identifier (int) or recognized string.
        output_path : str, optional
            Path to save the generated matplotlib figure.
        title : str, optional
            Custom figure title. If ``None``, an automatic title is generated.
        show : bool, optional
            If ``True``, displays the figure.
        dpi : int, optional
            Resolution used when saving the figure. Default is 300.

        Returns
        -------
        matplotlib.figure.Figure
            Generated covariance figure.
        """
        if format not in ["png", "jpg", "jpeg", "pdf"]:
            raise errors.UserInputError(
                "Format must be either 'png', 'jpg', 'jpeg' or 'pdf'"
            )
        if not output_path.endswith(f".{format}"):
            output_path = output_path + f".{format}"
        with open(output_path, "w") as f:
            None

        iso_reac_horizontal = methods.normalize_iso_reac(iso_reac_horizontal)
        iso_reac_vertical = methods.normalize_iso_reac(iso_reac_vertical)

        covariance_block = self.get_covariance_block(
            iso_reac_horizontal, iso_reac_vertical
        )
        if covariance_block is None:
            raise errors.MissingDataError(
                f"Couldn't find covariance data for horizontal pair {iso_reac_horizontal} and vertical pair {iso_reac_vertical}"
            )

        same_pair = iso_reac_horizontal == iso_reac_vertical
        covariance_horizontal = None
        covariance_vertical = None
        horizontal_label = None
        vertical_label = None

        if not same_pair:
            covariance_horizontal = self.get_covariance_block(
                iso_reac_horizontal, iso_reac_horizontal
            )
            covariance_vertical = self.get_covariance_block(
                iso_reac_vertical, iso_reac_vertical
            )

            if covariance_horizontal is None or covariance_vertical is None:
                raise errors.MissingDataError(
                    "Couldn't find the auto-covariance blocks required to build the cross-covariance margins."
                )

            horizontal_label = f"{methods.convert_iso_id_to_string(iso_reac_horizontal[0])} ({methods.reac_trad.get(str(iso_reac_horizontal[1]), f'REAC_{iso_reac_horizontal[1]}').lower()})"
            vertical_label = f"{methods.convert_iso_id_to_string(iso_reac_vertical[0])} ({methods.reac_trad.get(str(iso_reac_vertical[1]), f'REAC_{iso_reac_vertical[1]}').lower()})"

        if title == None:
            title = (
                f"Covariances {methods.convert_iso_id_to_string(iso_reac_horizontal[0])} {methods.reac_trad.get(str(iso_reac_horizontal[1]), f'REAC_{iso_reac_horizontal[1]}').lower()} [{self.group_nb}g]"
                if same_pair
                else f"Cross-covariances {methods.convert_iso_id_to_string(iso_reac_horizontal[0])} [{self.group_nb}g]"
            )

        fig = plots.plot_specific_covariance_matrix(
            covariance_block=covariance_block,
            e_bins=self.e_bins,
            title=title,
            covariance_horizontal=covariance_horizontal,
            covariance_vertical=covariance_vertical,
            horizontal_label=horizontal_label,
            vertical_label=vertical_label,
        )

        if output_path is not None:
            fig.savefig(output_path, dpi=dpi)
        if show:
            plt.show()

        plt.close(fig)

        return fig


class Assimilation:
    """
    A class to compute the GLLSM assimilation process.

    Attributes
    -----------
    bench_cases : list of Case
        List of benchmark cases.
    bench_list : DataFrame
        DataFrame containing calculated data of the benchmark cases, after assimilation.
    appl_case : Case
        Application case.
    cov_data : NDCovariances
        Covariance data object.
    bias : Bias
        Bias object of the application case, after assimilation process.
    prior_uncertainty : Uncertainty
        A priori uncertainty of the application case (as an Unceratinty object), before assimilation.
    post_uncertainty : Uncertainty
        A posteriori uncertainty of the application case (as an Unceratinty object), after assimilation.
    output_html_path : str
        Path to save the output HTML file.
    plotting_unit : str
        Unit for the sensitivity coefficients and uncertainty/bias contributions when plotted. Can be "relative" or "pcm". Defaults to "relative".
    Ck_threshold : float
        Threshold for the Ck value to filter out benchmark cases.
    targetted_chi2 : float
        Targetted chi2 value to to filter out benchmark cases.
    filtering_chi2_method : "delta" or "diagonal"
        Method for filtering chi2 values.
    iso_reac_list : list of tuples if ints
        List of isotope-reaction pairs (iso_ID, reac_ID) to consider for assimilation.
    reac_list : list of int or str, optional
        List of reactions considered for assimilation.
    iso_list : list of int or str, optional
        List of isotopes considered for assimilation.
    exclude_iso : list of int or str, optional
        List of isotopes to exclude from assimilation.
    exclude_reac : list of int or str, optional
        List of reactions to exclude from assimilation.
    isotopes_to_detail : list of int or str, optional
        List of isotopes to provide detailed variances-covariances (as heatmaps) in the HTML outputfile.
    MOS : float
        Margin of Subcriticality (default 0.05). Used in USL calculations: USL = 1 - CM - MOS.
    prior_chi2 : float
        A priori global chi-squared per benchmark.
    post_chi2 : float
        A posteriori global chi-squared per benchmark.
    bias_std : float
        Standard deviation of the bias population across assimilated benchmarks.
    USL_gllsm : dict
        GLLSM Upper Subcritical Limit results. Keys: ``'USL'``, ``'calculational_margin'``, ``'bias'``, ``'std'``, ``'K'``, ``'N'``, ``'coverage'``, ``'confidence'``.
    USL_parametric : dict
        Parametric USL results (assumes normal C/E distribution). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta'``, ``'sigma_beta'``, ``'kappa'``, ``'k_bar'``,
        ``'Delta_m'``, ``'s_k'``, ``'sigma_bar_k'``, ``'N'``, ``'coverage'``, ``'confidence'``, ``'shapiro_stat'``, ``'shapiro_pvalue'``, ``'normality_passed'``.
    USL_nonparametric : dict
        Nonparametric rank-order USL results (distribution-free). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta'``, ``'sigma_beta'``, ``'min_k_tilde'``,
        ``'Delta_m'``, ``'sigma_worst'``, ``'CNP'``, ``'m_NP'``, ``'N'``, ``'coverage'``, ``'n_sigma'``.
        ``'USL'`` and ``'calculational_margin'`` are ``None`` when CNP ≤ 0.4 (insufficient benchmarks).
    USL_whisper : dict
        Whisper extreme-value USL results (Ck-weighted). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta_ev'``, ``'sigma_beta'``, ``'Delta_m'``,
        ``'m'``, ``'m_tilde'``, ``'m0'``, ``'N'``, ``'confidence'``, ``'ck_max'``, ``'ck_acc'``, ``'w_req'``, ``'w_sum'``, ``'noncoverage_penalty'``.
    USL_trending : dict
        Linear trending USL results (single-sided lower tolerance band). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta_0'``, ``'beta_1'``,
        ``'beta_x'``, ``'sigma_beta_x'``, ``'S_p'``, ``'sigma_fit'``, ``'sigma_bar'``, ``'S_xx'``, ``'x_bar'``, ``'k_bar'``, ``'x_eval'``,
        ``'Delta_m'``, ``'N'``, ``'confidence'``, ``'coverage'``, ``'t_fit'``, ``'t_critical'``, ``'trend_significant'``.
        ``'USL'`` and ``'calculational_margin'`` are ``None`` when N < 3 (insufficient benchmarks).
    [+ explicit internal attributes...]

    Methods
    --------
    export_to_html(output_html_path, plotting_unit="pcm", isotopes_to_detail=[]):
        Exports the results of the assimilation process to an HTML file with interactive plots.
    export_appl_case_sensi_to_html(output_html_path, show=False):
        Exports the application-case sensitivity data to an interactive HTML file.
    plot_delta_mu_profiles(output_path, ...):
        Exports static energy profiles of the nuclear-data adjustment.
    plot_delta_mu_integrals(output_path, ...):
        Exports static integral plots of the nuclear-data adjustment.
    [+ explicit internal methods...]
    """

    @log_exec()
    def __init__(
        self,
        benchmarks_list: list,
        cov_data: NDCovariances,
        appl_case=None,
        iso_reac_list: list = None,
        reac_list: list = None,
        iso_list: list = None,
        exclude_iso: list = None,
        exclude_reac: list = None,
        Ck_threshold: float = None,
        targetted_chi2: float = None,
        filtering_chi2_method: str = "delta",
        expe_correlations=None,
        output_html_path=None,
        plotting_unit: str = "pcm",
        isotopes_to_detail=[],
        MOS: float = 0.05,
        gllsm: bool = True,
        validation_methods: bool = True
    ) -> None:
        """
        Initializes the Assimilation object.

        Parameters
        -----------
        benchmarks_list : list
            [Required] List of benchmark cases or sdf paths.
        appl_case : Case or sdf path
            [Required] Application case.
        cov_data : NDCovariances
            [Required] Covariance data object.
        output_html_path : str
            Path to save the output HTML file.
        plotting_unit : str
            Unit for the sensitivity coefficients and uncertainty/bias contributions when plotted. Can be "relative" or "pcm". Defaults to "relative".
        Ck_threshold : float, optional
            Threshold for the Ck value to filter out benchmark cases.
        targetted_chi2 : float, optional
            Targetted chi2 value to filter out benchmark cases.
        filtering_chi2_method : "delta" or "diagonal"
            Method for filtering based on chi2 values. Defaults to "delta".
        iso_reac_list : list of tuples (int ISO, int REAC), optional
            List of isotope-reaction pairs (iso_ID, reac_ID) to consider for assimilation.
        reac_list : list of int or str, optional
            List of reactions to consider for assimilation.
        iso_list : list of int or str, optional
            List of isotopes to consider for assimilation.
        exclude_iso : list of int or str, optional
            List of isotopes to exclude from assimilation.
        exclude_reac : list of int or str, optional
            List of reactions to exclude from assimilation.
        isotopes_to_detail : list of int or str, optional
            List of isotopes to provide detailed variances-covariances (as heatmaps) in the HTML outputfile.
        expe_correlations : numpy.ndarray or list of lists, optional
            Symmetric correlation matrix (N x N) between benchmark experimental responses.
            Must follow the same ordering as benchmarks_list.
            Values must be between 0 and 1 (inclusive). Diagonal is ignored (overwritten to 1).
        MOS : float, optional
            Margin of Subcriticality (default 0.05). Used in USL calculations: USL = 1 - CM - MOS.
        gllsm : bool, optional
            Flag to indicate whether to compute the GLLS method.
        validation_methods : bool, optional
            Flag to indicate whether to perform validation methods.
        """

        self.bench_cases = benchmarks_list[:]

        # Store the original covariance data object
        self.cov_data = cov_data

        if not validation_methods and not gllsm :
            raise errors.UserInputError("Either validation_methods or gllsm must be True.")

        for i, bench_data in enumerate(self.bench_cases):
            if isinstance(bench_data, (Path, str)):

                self.bench_cases[i] = Case(sdf_path=bench_data)

            elif isinstance(bench_data, Case):
                None

            else:
                raise errors.SensInputError(
                    f"Wrong sensitivity type for {i+1}th case of the benchmarks list : {bench_data} - Choose case object, Path, or string"
                )

            if (
                self.bench_cases[i].resp_expe == None
                or self.bench_cases[i].sigma_resp_expe == None
            ):
                raise errors.SensInputError(
                    f"The case {self.bench_cases[i].casename} is used as a experimental benchmark case but doesn't have an experimental response value/sigma - Check you sdf file or your case construction (arguments)"
                )

        if isinstance(appl_case, (Path, str)):
            appl_case = Case(sdf_path=appl_case)

        elif isinstance(appl_case, Case):
            appl_case = appl_case
        elif appl_case == None:
            None
        else:
            raise errors.SensInputError(
                "Wrong sensitivity type for application case data - Choose case, Path, or string"
            )

        if iso_reac_list != None:
            for i, pair in enumerate(iso_reac_list):
                if not isinstance(pair, tuple):
                    raise errors.UserInputError(
                        f"The isotope-reaction pair '{pair}' should be a tuple."
                    )

        self.output_html_path = output_html_path

        self.Ck_threshold = Ck_threshold
        if Ck_threshold != None and appl_case == None:
            raise errors.UserInputError(
                "Ck_threshold requires an application case (Ck is computed between the application case and the benchmarks)."
            )

        self.targetted_chi2 = targetted_chi2

        if filtering_chi2_method not in ["delta", "diagonal"]:
            raise Exception(
                'The filtering chi2 method available currently are "delta" or "diagonal"'
            )

        self.filtering_chi2_method = filtering_chi2_method

        # Validate and store experimental correlations
        if expe_correlations is not None:
            expe_correlations = np.array(expe_correlations, dtype=float)
            n_bench = len(self.bench_cases)
            if expe_correlations.shape != (n_bench, n_bench):
                raise errors.DimError(
                    f"expe_correlations must be a ({n_bench}, {n_bench}) matrix matching the number of benchmarks, got {expe_correlations.shape}"
                )
            # Symmetry check
            if not np.allclose(expe_correlations, expe_correlations.T):
                raise errors.UserInputError(
                    "expe_correlations must be a symmetric matrix"
                )
            # Values in [0, 1] check (off-diagonal)
            off_diag_mask = ~np.eye(n_bench, dtype=bool)
            if np.any(expe_correlations[off_diag_mask] < 0) or np.any(
                expe_correlations[off_diag_mask] > 1
            ):
                raise errors.UserInputError(
                    "expe_correlations off-diagonal values must be between 0 and 1"
                )
        self.expe_correlations = expe_correlations

        self.bench_list = pd.DataFrame(
            {"PATH": [bench_case.sdf_path for bench_case in self.bench_cases]}
        )

        bench_resp_expe = [bench.resp_expe for bench in self.bench_cases]
        bench_sigma_expe = [bench.sigma_resp_expe for bench in self.bench_cases]
        bench_resp_calc = [bench.resp_calc for bench in self.bench_cases]
        bench_sigma_calc = [bench.sigma_resp_calc for bench in self.bench_cases]
        bench_CE_prior = [
            round((bench.resp_calc - bench.resp_expe) * 1e5)
            for bench in self.bench_cases
        ]

        (
            self.bench_list["RESP EXPE"],
            self.bench_list["SIGMA RESP EXPE"],
            self.bench_list["RESP CALC"],
            self.bench_list["SIGMA RESP CALC"],
            self.bench_list["C_PRIOR - E (pcm)"],
            self.bench_list["INDIVIDUAL CHI2"],
            self.bench_list["REMOVED"],
        ) = (
            bench_resp_expe,
            bench_sigma_expe,
            bench_resp_calc,
            bench_sigma_calc,
            bench_CE_prior,
            [
                None for i in range(len(self.bench_cases))
            ],
            [
                False for i in range(len(self.bench_cases))
            ],
        )

        self.appl_case = appl_case

        self.make_sensimat_covmat_casevec_expemat_and_deltaCE(
            iso_reac_list=iso_reac_list,
            reac_list=reac_list,
            iso_list=iso_list,
            exclude_iso=exclude_iso,
            exclude_reac=exclude_reac,
        )

        self.check_dimmensions()

        methods.check_correspondences(
            sensi_vec=self.case_vec,
            cov_mat=self.cov_mat,
            iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
        )

        if self.appl_case != None:
            self.e_bins = self.appl_case.e_bins
        else:
            self.e_bins = self.bench_cases[0].e_bins

        self.MOS = MOS
        self.gllsm = gllsm
        self.validation_methods = validation_methods
        if self.appl_case == None and self.validation_methods:
            # Whisper and trending methods are built on the application/benchmark Ck
            warn(
                "No application case: the Whisper and trending validation methods (based on the application/benchmarks similarity Ck) are disabled."
            )

        self.calcul_SexpW0SexpT()
        self.calcul_prior_uncertainty()
        self.calcul_bench_Ck()
        if self.gllsm:
            self.calcul_matrix_assimilation()
            self.calcul_SexpW1SexpT()
            self.calcul_bias()
            self.calcul_post_chi2()
            self.calcul_post_uncertainty()
            self.calcul_bias_std()
            self.calcul_USL_gllsm()
        if self.validation_methods:
            self.calcul_USL_parametric()
            self.calcul_USL_nonparametric()
            self.calcul_USL_whisper()
            self.calcul_USL_trending()
        self.export_to_html(
            output_html_path=self.output_html_path,
            plotting_unit=plotting_unit,
            isotopes_to_detail=isotopes_to_detail,
        )

    def make_sensimat_covmat_casevec_expemat_and_deltaCE(
        self,
        iso_reac_list: list = None,
        reac_list: list = None,
        iso_list: list = None,
        exclude_iso: list = None,
        exclude_reac: list = None,
    ):
        """Create sensitivity matrix, covariance matrix, case vector, experimental matrix, and delta C-E.

        Parameters
        ----------
        iso_reac_list : list of tuples (int ISO, int REAC), optional
            List of (isotope, reaction) tuples to consider
        reac_list : list, optional
            List of reactions to consider
        iso_list : list, optional
            List of isotopes to consider
        exclude_iso : list, optional
            List of isotopes to exclude
        exclude_reac : list, optional
            List of reactions to exclude
        """
        # Construct the sensitivity vectors and covariances matrix from the iso_reac_list given or the union of every case's iso_reac_list
        if self.appl_case != None:
            sensi_vecs, cov_mat, iso_reac_list = (
                methods.make_sensi_vectors_and_cov_matrix(
                    cases_list=[*self.bench_cases, self.appl_case],
                    cov_data=self.cov_data,
                    operation="union",
                    iso_reac_list=iso_reac_list,
                    reac_list=reac_list,
                    iso_list=iso_list,
                    exclude_iso=exclude_iso,
                    exclude_reac=exclude_reac,
                )
            )
            benchmark_vecs = sensi_vecs[: len(self.bench_cases)]
            case_vec = sensi_vecs[-1]
        else:
            sensi_vecs, cov_mat, iso_reac_list = (
                methods.make_sensi_vectors_and_cov_matrix(
                    cases_list=[*self.bench_cases],
                    cov_data=self.cov_data,
                    operation="union",
                    iso_reac_list=iso_reac_list,
                    reac_list=reac_list,
                    iso_list=iso_list,
                    exclude_iso=exclude_iso,
                    exclude_reac=exclude_reac,
                )
            )
            benchmark_vecs = sensi_vecs
            case_vec = []

        # Construct the sensitivity benchmarks matrix, the experimental response matrix, and the C-E vector
        sensi_matrix = []
        for benchmark_vec in benchmark_vecs:
            sensi_matrix.append(benchmark_vec)

        self.bench_sensi_mat = np.array(sensi_matrix)
        self.case_vec = np.array(case_vec)
        self.cov_mat = cov_mat
        self.iso_reac_list = iso_reac_list
        self.iso_list = list(set([iso for (iso, reac) in self.iso_reac_list]))
        self.reac_list = list(set([reac for (iso, reac) in self.iso_reac_list]))

        expe_mat = np.zeros((len(self.bench_cases), len(self.bench_cases)), dtype=float)
        delta_CE_vec = np.zeros(len(self.bench_cases), dtype=float)

        for idx, bench_case in enumerate(self.bench_cases):
            # expe_mat[idx, idx] = bench_case.sigma_resp_expe**2 / bench_case.resp_expe**2
            expe_mat[idx, idx] = bench_case.sigma_resp_expe**2 / bench_case.resp_calc**2
            # delta_CE_vec[idx] = (bench_case.resp_calc - bench_case.resp_expe) / bench_case.resp_expe
            delta_CE_vec[idx] = (
                bench_case.resp_calc - bench_case.resp_expe
            ) / bench_case.resp_calc

        # Fill off-diagonal terms with experimental correlations
        if self.expe_correlations is not None:
            for i in range(len(self.bench_cases)):
                for j in range(len(self.bench_cases)):
                    if i != j:
                        rho_ij = self.expe_correlations[i, j]
                        expe_mat[i, j] = (
                            rho_ij
                            * (
                                self.bench_cases[i].sigma_resp_expe
                                / self.bench_cases[i].resp_calc
                            )
                            * (
                                self.bench_cases[j].sigma_resp_expe
                                / self.bench_cases[j].resp_calc
                            )
                        )

        self.expe_mat = np.array(expe_mat)
        self.delta_CE_vec = np.array(delta_CE_vec)

    def check_dimmensions(self):
        if (
            not len(self.bench_cases)
            == np.shape(self.bench_sensi_mat)[0]
            == np.shape(self.expe_mat)[0]
            == np.shape(self.expe_mat)[1]
            == len(self.delta_CE_vec)
        ):

            raise errors.DimError(
                "The vertical dimension of the benchmarks matrix is not equal to the length of the benchmark list"
            )

        if self.appl_case != None:
            if (
                not np.shape(self.cov_mat)[0]
                == np.shape(self.cov_mat)[1]
                == len(self.case_vec)
                == np.shape(self.bench_sensi_mat)[1]
            ):

                raise errors.DimError(
                    f"The sensitivities and uncertainties data doesn't have the same dimensions - Check your energy groups number - (or internal iso-reac variable error)\n\
                    DIMENSIONS : Cov Mat {np.shape(self.cov_mat)[0]} (should be square matrix) | Application Case Vec {len(self.case_vec)} | Bench Mat (vertical axe) {np.shape(self.bench_sensi_mat)[1]}"
                )

            if self.appl_case.group_nb != int(
                np.shape(self.cov_mat)[0] / len(self.iso_reac_list)
            ):
                raise errors.DimError(
                    f"The energy group number of your application case is not equal to the covariance matrix group number - Check your sdf file {self.appl_case.casename}, and you covariance file"
                )
        else:
            if (
                not np.shape(self.cov_mat)[0]
                == np.shape(self.cov_mat)[1]
                == np.shape(self.bench_sensi_mat)[1]
            ):

                raise errors.DimError(
                    f"The sensitivities and uncertainties data doesn't have the same dimensions - Check your energy groups number - (or internal iso-reac variable error)\n\
                    DIMENSIONS : Cov Mat {np.shape(self.cov_mat)[0]} (should be square matrix) | Application Case Vec {len(self.case_vec)} | Bench Mat (vertical axe) {np.shape(self.bench_sensi_mat)[1]}"
                )

        if self.appl_case != None:
            self.group_nb = self.appl_case.group_nb
        else:
            self.group_nb = self.bench_cases[0].group_nb

    def calcul_SexpW0SexpT(self):
        self._W0SexpT = self.cov_mat @ self.bench_sensi_mat.T
        self._SexpW0SexpT = self.bench_sensi_mat @ self._W0SexpT

    @log_exec()
    def calcul_prior_uncertainty(self):

        SexpW0SexpT = self._SexpW0SexpT

        self.bench_list["UNC_PRIOR (pcm)"] = [
            (bench.resp_calc * sqrt(unc)) * 1e5
            for bench, unc in zip(self.bench_cases, np.diag(SexpW0SexpT))
        ]

        if self.appl_case != None:
            self.prior_uncertainty = Uncertainty(
                appl_case=self.appl_case,
                cov_data=self.cov_data,
                sensi_vec=self.case_vec,
                resp_calc=self.appl_case.resp_calc,
                cov_mat=self.cov_mat,
                iso_reac_list=self.iso_reac_list,
            )
            return self.prior_uncertainty

    def calcul_bench_Ck(self):
        # Compute Ck similarity coefficients between the application case and the benchmark cases
        if self.appl_case == None:
            self.bench_list["Ck"] = [None] * len(self.bench_cases)
            return

        SexpW0SexpT = self._SexpW0SexpT
        
        norm_sensi_case = self.case_vec @ self.cov_mat @ self.case_vec
        norm_sensi_bench_vector = np.diag(SexpW0SexpT)
        # Compute dot products for all benchmark cases at once
        case_cov_products = np.array(
            [
                self.case_vec @ self.cov_mat @ self.bench_sensi_mat[i, :]
                for i in range(len(self.bench_cases))
            ]
        )
        Ck_bench = np.where(
            (norm_sensi_case == 0) | (norm_sensi_bench_vector == 0),
            0,
            np.sqrt(
                np.abs(
                    case_cov_products**2 / (norm_sensi_case * norm_sensi_bench_vector)
                )
            ),
        ).tolist()

        self.bench_list["Ck"] = Ck_bench

    def calcul_matrix_assimilation(self):

        # Function to filter out experiments with high contributions to a priori global Chi2
        def filter_chi2(W0SexpT, C_SexpW0SexpT_inv):

            if self.prior_chi2 > self.targetted_chi2:

                individual_chi2 = []
                if self.filtering_chi2_method == "delta":
                    for i in range(len(self.bench_cases)):

                        C_i = np.delete(self.expe_mat, (i), axis=0)
                        C_i = np.delete(C_i, (i), axis=1)
                        Sexp_i = np.delete(self.bench_sensi_mat, (i), axis=0)
                        delta_CE_i = np.delete(self.delta_CE_vec, (i))

                        W0SexpT_i = self.cov_mat @ Sexp_i.T
                        SexpW0SexpT_i = Sexp_i @ W0SexpT_i
                        C_SexpW0SexpT_i = np.add(C_i, SexpW0SexpT_i)

                        # INVERSION
                        C_SexpW0SexpT_inv_i = _inv_spd(C_SexpW0SexpT_i)

                        individual_chi2.append(
                            self.prior_chi2 * len(self.bench_cases)
                            - delta_CE_i @ C_SexpW0SexpT_inv_i @ delta_CE_i.T
                        )

                elif self.filtering_chi2_method == "diagonal":
                    # delta_CE_vec is relative (C-E)/C, consistently with C_SexpW0SexpT_inv
                    for i in range(len(self.bench_cases)):

                        individual_chi2.append(
                            self.delta_CE_vec[i] ** 2 * C_SexpW0SexpT_inv[i][i]
                        )

                self.bench_list["INDIVIDUAL CHI2"] = individual_chi2

                # --- Those arrays are changing over time, everytime a bench case is removed
                C_SexpW0SexpT_inv_i = None
                chi2_list, C_i, Sexp_i, delta_CE_i = (
                    copy.deepcopy(individual_chi2),
                    copy.deepcopy(self.expe_mat),
                    copy.deepcopy(self.bench_sensi_mat),
                    copy.deepcopy(self.delta_CE_vec),
                )
                # Positions (in bench_list) of the benchmarks still used
                remaining_rows = list(range(len(self.bench_cases)))
                for i in range(len(self.bench_cases)):

                    if len(chi2_list) == 1:
                        raise errors.UserInputError(
                            "Your Chi2 filtering threshold is leading to the removal of every benchmark case of your list. Please, choose other benchmark cases, or increasing your threshold."
                        )
                    indiv_chi2_idx = int(np.argmax(chi2_list))
                    removed_row = self.bench_list.index[
                        remaining_rows.pop(indiv_chi2_idx)
                    ]

                    bench_path_to_remove = self.bench_list.at[removed_row, "PATH"]
                    self.bench_list.at[removed_row, "REMOVED"] = True

                    write_and_print(
                        f"{2*'    '}Assimilation - Removing benchmark {os.path.basename(bench_path_to_remove)} from assimilation ...\n - Individual Chi2 to remove : {chi2_list[indiv_chi2_idx]}"
                    )

                    C_i = np.delete(C_i, (indiv_chi2_idx), axis=0)
                    C_i = np.delete(C_i, (indiv_chi2_idx), axis=1)
                    Sexp_i = np.delete(Sexp_i, (indiv_chi2_idx), axis=0)
                    delta_CE_i = np.delete(delta_CE_i, (indiv_chi2_idx))
                    chi2_list.pop(indiv_chi2_idx)

                    W0SexpT_i = self.cov_mat @ Sexp_i.T
                    SexpW0SexpT_i = Sexp_i @ W0SexpT_i
                    C_SexpW0SexpT_i = np.add(C_i, SexpW0SexpT_i)

                    C_SexpW0SexpT_inv_i = _inv_spd(C_SexpW0SexpT_i)

                    chi2 = delta_CE_i @ C_SexpW0SexpT_inv_i @ delta_CE_i.T
                    chi2 = chi2 / len(chi2_list)

                    if chi2 < self.targetted_chi2:
                        self.prior_chi2 = chi2
                        write_and_print(
                            f"{2*'    '}Assimilation - Chi2 removal {i+1} result : {chi2}"
                        )
                        break

                    write_and_print(
                        f"{2*'    '}Assimilation - Chi2 removal {i+1} result : {chi2}"
                    )

                self.bench_sensi_mat = Sexp_i
                self.expe_mat = C_i
                self.delta_CE_vec = delta_CE_i

                self.B_mat = W0SexpT_i @ C_SexpW0SexpT_inv_i

                self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

                self.cov_mat_delta = csr_matrix(
                    self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
                )

            else:
                self.B_mat = W0SexpT @ C_SexpW0SexpT_inv

                self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

                self.cov_mat_delta = csr_matrix(
                    self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
                )

        # Function to filter out experiments with low Ck similarity coefficients
        def filter_Ck():

            C_SexpW0SexpT_inv_i = None
            C_i, Sexp_i, delta_CE_i = (
                copy.deepcopy(self.expe_mat),
                copy.deepcopy(self.bench_sensi_mat),
                copy.deepcopy(self.delta_CE_vec),
            )

            for i in range(len(self.bench_list)):

                if (
                    self.bench_list["Ck"][i] < self.Ck_threshold
                    and self.bench_list.at[i, "REMOVED"] == False
                ):
                    self.bench_list.at[i, "REMOVED"] = True

                    write_and_print(
                        f"{2*'    '}Assimilation - Removing benchmark {os.path.basename(self.bench_list['PATH'][i])} from assimilation ...\n - Ck to remove : {self.bench_list['Ck'][i]}"
                    )

                    indiv_ck_idx = i - sum(self.bench_list["REMOVED"][:i])

                    C_i = np.delete(C_i, (indiv_ck_idx), axis=0)
                    C_i = np.delete(C_i, (indiv_ck_idx), axis=1)
                    Sexp_i = np.delete(Sexp_i, (indiv_ck_idx), axis=0)
                    delta_CE_i = np.delete(delta_CE_i, (indiv_ck_idx))

            if len(delta_CE_i) == 0:
                raise errors.UserInputError(
                    "Your Ck filtering threshold is leading to the removal of every benchmark case of your list. Please, choose other benchmark cases, or increasing your threshold."
                )
            self.bench_sensi_mat = Sexp_i
            self.expe_mat = C_i
            self.delta_CE_vec = delta_CE_i

            W0SexpT = self.cov_mat @ self.bench_sensi_mat.T

            SexpW0SexpT = self.bench_sensi_mat @ W0SexpT

            C_SexpW0SexpT = np.add(self.expe_mat, SexpW0SexpT)

            C_SexpW0SexpT_inv = _inv_spd(C_SexpW0SexpT)

            self.B_mat = W0SexpT @ C_SexpW0SexpT_inv

            self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

            self.cov_mat_delta = csr_matrix(
                self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
            )

        # Beginning of the assimilation process
        W0SexpT = self._W0SexpT
        SexpW0SexpT = self._SexpW0SexpT

        C_SexpW0SexpT = np.add(self.expe_mat, SexpW0SexpT)

        # Inversion
        C_SexpW0SexpT_inv = _inv_spd(C_SexpW0SexpT)

        # Compute a priori global Chi2
        chi2 = self.delta_CE_vec @ C_SexpW0SexpT_inv @ self.delta_CE_vec.T
        chi2 = chi2 / len(self.bench_cases)
        self.prior_chi2 = chi2

        write_and_print(f"{2*'    '}Assimilation - initial Chi2:")
        write_and_print(f"{2*'    '}    -> {self.prior_chi2}")

        # Filtering on chi2 and Ck if needed
        # Filter on chi2 before filter on Ck because Ck changes W0SexpT and C_SexpW0SexpT_inv
        if self.targetted_chi2 != None:
            filter_chi2(W0SexpT=W0SexpT, C_SexpW0SexpT_inv=C_SexpW0SexpT_inv)

        if self.Ck_threshold != None:
            filter_Ck()

        if self.Ck_threshold == None and self.targetted_chi2 == None:

            self.B_mat = W0SexpT @ C_SexpW0SexpT_inv

            self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

            self.cov_mat_delta = csr_matrix(
                self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
            )

        self.appl_to_bench_weights = (
            self.case_vec @ self.B_mat if self.appl_case != None else None
        )

        self.cov_mat_post = np.subtract(self.cov_mat, self.cov_mat_delta)

    def calcul_SexpW1SexpT(self):
        self._SexpW1SexpT = self.bench_sensi_mat @ (self.cov_mat_post @ self.bench_sensi_mat.T)

    @log_exec()
    def calcul_post_uncertainty(self):

        SexpW1SexpT = self._SexpW1SexpT

        bench_unc_post = []
        idx_present = 0
        for b in range(len(self.bench_list)):
            bench = self.bench_cases[b]
            if self.bench_list["REMOVED"][b] == False:
                bench_unc_post.append(
                    (bench.resp_calc * sqrt(SexpW1SexpT[idx_present, idx_present]))
                    * 1e5
                )
                idx_present += 1
            else:
                bench_unc_post.append("Not calculated")
        self.bench_list["UNC_POST (pcm)"] = bench_unc_post

        if self.appl_case != None:
            self.post_uncertainty = Uncertainty(
                appl_case=self.appl_case,
                cov_data=self.cov_data,
                sensi_vec=self.case_vec,
                resp_calc=self.appl_case.resp_calc,
                cov_mat=self.cov_mat_post,
                iso_reac_list=self.iso_reac_list,
            )
            return self.post_uncertainty

    @log_exec()
    def calcul_post_chi2(self):
        # Compute a posteriori global chi2 from the unrounded posterior calculated responses
        present = [
            b for b in range(len(self.bench_list)) if self.bench_list["REMOVED"][b] == False
        ]
        len_bench_cases = len(present)
        resp_calc_post = np.asarray(self._resp_calc_post, dtype=float)
        resp_expe = np.array([self.bench_cases[b].resp_expe for b in present], dtype=float)
        rel_sigma_expe = (
            np.array([self.bench_cases[b].sigma_resp_expe for b in present], dtype=float)
            / resp_calc_post
        )

        expe_mat_post = np.diag(rel_sigma_expe**2)
        if self.expe_correlations is not None:
            corr = self.expe_correlations[np.ix_(present, present)].copy()
            np.fill_diagonal(corr, 1.0)
            expe_mat_post = corr * np.outer(rel_sigma_expe, rel_sigma_expe)

        delta_CE_vec_post = (resp_calc_post - resp_expe) / resp_calc_post

        SexpW1SexpT = self._SexpW1SexpT

        C_SexpW1SexpT = np.add(expe_mat_post, SexpW1SexpT)

        # Inversion
        C_SexpW1SexpT_inv = _inv_spd(C_SexpW1SexpT)

        # Calcul initial Chi2
        chi2 = delta_CE_vec_post @ C_SexpW1SexpT_inv @ delta_CE_vec_post.T
        chi2 = chi2 / len_bench_cases
        self.post_chi2 = chi2

        return self.post_chi2

    @log_exec()
    def calcul_bias(self):

        bench_biases = self.bench_sensi_mat @ self.delta_mu
        # Convert to C-E unit
        bench_biases *= -1

        bench_CE_post = []
        self._resp_calc_post = []
        idx_present = 0
        for b in range(len(self.bench_list)):
            bench = self.bench_cases[b]
            if self.bench_list["REMOVED"][b] == False:
                resp_calc_post = bench.resp_calc * (1 - bench_biases[idx_present])
                self._resp_calc_post.append(resp_calc_post)
                bench_CE_post.append(round((resp_calc_post - bench.resp_expe) * 1e5))
                idx_present += 1
            else:
                bench_CE_post.append("Not calculated")

        self.bench_list["C_POST - E (pcm)"] = bench_CE_post

        self.bias = None
        if self.appl_case != None:
            self.bias = Bias(
                appl_case=self.appl_case,
                sensi_vec=self.case_vec,
                resp_calc=self.appl_case.resp_calc,
                delta_mu=self.delta_mu,
                iso_reac_list=self.iso_reac_list,
            )

        return self.bias

    @log_exec()
    def calcul_bias_std(self):
        self.bias_std = None

        if self.appl_case != None:
            bench_vari = [
                (row["UNC_PRIOR (pcm)"] / (1e5 * row["RESP CALC"])) ** 2
                + (row["SIGMA RESP EXPE"] / row["RESP CALC"]) ** 2
                for i, row in self.bench_list.iterrows()
                if row["REMOVED"] == False
            ]
            appl_to_bench_weights_squared = self.appl_to_bench_weights**2
            self.bias_std = np.sqrt(appl_to_bench_weights_squared @ bench_vari)

        return self.bias_std

    @log_exec()
    def calcul_USL_gllsm(self, coverage=0.95, confidence=0.95):
        """GLLSM-based method for USL.
        Uses the bias from GLLSM assimilation and a coverage factor approach.

        Parameters
        ----------
        coverage : float
            Proportion of the population to be bounded (default 0.95).
        confidence : float
            Confidence level that the bound holds (default 0.95).
        """
        N = len([i for i in self.bench_list["REMOVED"] if i == False])

        if self.bias is None or N < 2:
            reason = (
                "no application case"
                if self.bias is None
                else f"N = {N} < 2, coverage factor undefined"
            )
            write_and_print(
                f"{2*'    '}    -> GLLSM USL = Not calculable ({reason})"
            )
            self.USL_gllsm = {
                "bias": None if self.bias is None else (self.bias.value / 1e5),
                "std": self.bias_std,
                "K": None,
                "calculational_margin": None,
                "USL": None,
                "N": N,
                "coverage": coverage,
                "confidence": confidence,
            }
            return self.USL_gllsm

        bias = self.bias.value / 1e5
        K = self._kappa_tolerance_factor(
            coverage=coverage, confidence=confidence, N=N
        )
        CM = -bias + (K * self.bias_std)
        USL = 1.0 - CM - self.MOS

        self.USL_gllsm = {
            "bias": bias,
            "std": self.bias_std,
            "K": K,
            "calculational_margin": CM,
            "USL": USL,
            "N": N,
            "coverage": coverage,
            "confidence": confidence,
        }

        return self.USL_gllsm

    def _get_scaled_k_and_sigma(self):
        """Return scaled multiplication factors k_tilde_i and combined uncertainties sigma_i for non-removed benchmarks."""
        k_tilde_list = []
        sigma_list = []
        for b in range(len(self.bench_list)):
            if self.bench_list["REMOVED"][b]:
                continue
            bench = self.bench_cases[b]
            # k_tilde = k_calc / k_bench
            k_tilde = bench.resp_calc / bench.resp_expe
            # sigma = sqrt(sigma_bench² + sigma_calc²)  (combined uncertainty)
            sigma = sqrt(bench.sigma_resp_expe**2 + bench.sigma_resp_calc**2)
            k_tilde_list.append(k_tilde)
            sigma_list.append(sigma)
        return np.array(k_tilde_list), np.array(sigma_list)

    def _kappa_tolerance_factor(self, coverage, confidence, N):
        """Single-sided tolerance factor κ using noncentral t-distribution.
        Guarantees fraction coverage of the population is bounded at confidence level with N benchmarks.
        Used by both the GLLSM (coverage factor K) and the parametric USL methods.
        """
        nu = N - 1
        z_p = norm.ppf(coverage)
        delta = z_p * np.sqrt(N)
        t_q = nct.ppf(confidence, df=nu, nc=delta)
        kappa = t_q / np.sqrt(N)
        return kappa

    @log_exec()
    def calcul_USL_parametric(self, coverage=0.95, confidence=0.95):
        """Parametric method for USL.
        Requires normally distributed benchmark k (Shapiro-Wilk test is performed).

        Parameters
        ----------
        coverage : float
            Proportion of the population to be bounded (default 0.95).
        confidence : float
            Confidence level that the bound holds (default 0.95).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        N = len(k_tilde)

        if N < 2:
            # With a single benchmark, the variance formula (N/(N-1)) and the
            # noncentral t-distribution (df=N-1=0) are undefined.
            k_bar = float(k_tilde[0])
            beta = k_bar - 1.0
            write_and_print(
                f"{2*'    '}    -> Parametric USL = Not calculable (N = {N} < 2, variance and tolerance factor undefined)"
            )
            self.USL_parametric = {
                "k_bar": k_bar,
                "beta": beta,
                "Delta_m": max(0.0, beta),
                "s_k": None,
                "sigma_bar_k": None,
                "sigma_beta": None,
                "kappa": None,
                "calculational_margin": None,
                "USL": None,
                "N": N,
                "coverage": coverage,
                "confidence": confidence,
                "shapiro_stat": None,
                "shapiro_pvalue": None,
                "normality_passed": None,
            }
            return self.USL_parametric

        # Weights
        w = 1.0 / sigma**2
        W = np.sum(w)

        # Weighted mean k-bar
        k_bar = np.sum(w * k_tilde) / W

        # Bias
        beta = k_bar - 1.0

        # Nonconservative bias adjustment
        Delta_m = max(0.0, beta)

        # Weighted standard deviation s_k²
        s_k_sq = (1.0 / W) * (N / (N - 1)) * np.sum(w * (k_tilde - k_bar) ** 2)

        # Average variance sigma_bar_k²
        sigma_bar_k_sq = N / W

        # Pooled standard deviation sigma_beta
        sigma_beta = sqrt(s_k_sq + sigma_bar_k_sq)

        # Single-sided tolerance factor
        kappa = self._kappa_tolerance_factor(coverage, confidence, N)

        # Calculational margin
        CM = -beta + kappa * sigma_beta + Delta_m

        # Shapiro-Wilk normality test on scaled k values
        if N >= 3 and np.ptp(k_tilde) > 0:
            stat_sw, pvalue_sw = shapiro(k_tilde)
            normality_passed = bool(pvalue_sw > 0.05)
        else:
            if N >= 3:
                warn(
                    "Parametric USL - all the benchmark scaled k values are identical: the Shapiro-Wilk normality test is not applicable."
                )
            stat_sw, pvalue_sw = None, None
            normality_passed = None

        USL_parametric = 1.0 - CM - self.MOS

        self.USL_parametric = {
            "k_bar": k_bar,
            "beta": beta,
            "Delta_m": Delta_m,
            "s_k": sqrt(s_k_sq),
            "sigma_bar_k": sqrt(sigma_bar_k_sq),
            "sigma_beta": sigma_beta,
            "kappa": kappa,
            "calculational_margin": CM,
            "USL": USL_parametric,
            "N": N,
            "coverage": coverage,
            "confidence": confidence,
            "shapiro_stat": stat_sw,
            "shapiro_pvalue": pvalue_sw,
            "normality_passed": normality_passed,
        }

        write_and_print(
            f"{2*'    '}    -> Parametric USL = {USL_parametric:.5f}  (Calculational margin = {CM:.5f}, beta = {beta:.5f}, kappa = {kappa:.2f}, N = {N})"
        )

        return self.USL_parametric

    # ============================================================
    #  Nonparametric Rank-Order Method
    # ============================================================

    @log_exec()
    def calcul_USL_nonparametric(self, coverage=0.95, n_sigma=1.645):
        """Nonparametric rank-order method for USL.

        Parameters
        ----------
        coverage : float
            Proportion of the population for CNP calculation (default 0.95).
        n_sigma : float
            Confidence multiplier for benchmark uncertainty (default 1.645, i.e. ~95% confidence).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        N = len(k_tilde)

        # Bias = min(k_tilde) - 1
        idx_min = np.argmin(k_tilde)
        beta = k_tilde[idx_min] - 1.0

        # Bias uncertainty = combined uncertainty of the worst-case benchmark at chosen confidence
        sigma_beta = n_sigma * sigma[idx_min]

        # Nonconservative bias adjustment
        Delta_m = max(0.0, beta)

        # Nonparametric confidence level CNP
        CNP = 1.0 - coverage**N

        # Nonparametric margin
        if CNP > 0.9:
            m_NP = 0.00
        elif CNP > 0.8:
            m_NP = 0.01
        elif CNP > 0.7:
            m_NP = 0.02
        elif CNP > 0.6:
            m_NP = 0.03
        elif CNP > 0.5:
            m_NP = 0.04
        elif CNP > 0.4:
            m_NP = 0.05
        else:
            m_NP = None  # Additional data needed

        # Calculational margin = -beta + sigma_beta + Delta_m + m_NP
        if m_NP is not None:
            CM = -beta + sigma_beta + Delta_m + m_NP
        else:
            CM = None

        # USL
        USL_nonparametric = 1.0 - CM - self.MOS if CM is not None else None

        self.USL_nonparametric = {
            "min_k_tilde": k_tilde[idx_min],
            "beta": beta,
            "Delta_m": Delta_m,
            "sigma_worst": sigma[idx_min],
            "sigma_beta": sigma_beta,
            "CNP": CNP,
            "m_NP": m_NP,
            "calculational_margin": CM,
            "USL": USL_nonparametric,
            "N": N,
            "coverage": coverage,
            "n_sigma": n_sigma,
        }

        if USL_nonparametric is not None:
            write_and_print(
                f"{2*'    '}    -> Nonparametric USL = {USL_nonparametric:.5f}  (Calculational margin = {CM:.5f}, CNP = {CNP:.4f}, m_NP = {m_NP}, N = {N})"
            )
        else:
            write_and_print(
                f"{2*'    '}    -> Nonparametric USL = Not calculable (CNP = {CNP:.4f} < 0.4 - Additional data needed)"
            )

        return self.USL_nonparametric

    # ============================================================
    #  Whisper Extreme-Value Methodology
    # ============================================================

    def _whisper_benchmark_weights(self, w_min=25, w_penalty=100):
        """Compute Whisper-style benchmark weights based on Ck similarity (Eqs. 34-35).

        Parameters
        ----------
        w_min : float
            Minimum required sample weight (default 25).
        w_penalty : float
            Penalty for not having a perfectly similar benchmark (default 100).

        Returns
        -------
        weights : np.ndarray
            Weight for each non-removed benchmark (scaled so max = 1).
        ck_max : float
            Maximum Ck among non-removed benchmarks.
        ck_acc : float
            Acceptance Ck threshold that was found.
        w_req : float
            Required sample weight.
        w_sum : float
            Actual sum of weights.
        """
        ck_values = []
        for b in range(len(self.bench_list)):
            if not self.bench_list["REMOVED"][b]:
                ck_values.append(self.bench_list["Ck"][b])
        ck_values = np.array(ck_values)

        # Clip negative Ck to zero (as Whisper does)
        ck_values = np.maximum(ck_values, 0.0)

        ck_max = np.max(ck_values) if len(ck_values) > 0 else 0.0

        # Required weight (Eq. 35)
        w_req = w_min + w_penalty * (1.0 - ck_max)

        # Iterative search for ck_acc so that sum(w_i) = w_req (Eqs. 33-34)
        def weight_sum_for_ck_acc(ck_acc):
            if ck_max <= ck_acc:
                return 0.0
            wi = np.maximum(0.0, (ck_values - ck_acc) / (ck_max - ck_acc))
            return np.sum(wi)

        # Total possible weight (all benchmarks included, ck_acc = 0 or below)
        w_total = weight_sum_for_ck_acc(0.0)

        if w_total <= w_req:
            # Not enough weight even with all benchmarks -> use all, with noncoverage penalty later
            ck_acc = 0.0
            weights = (
                np.maximum(0.0, (ck_values - ck_acc) / (ck_max - ck_acc))
                if ck_max > 0
                else np.zeros_like(ck_values)
            )
            w_sum = np.sum(weights)
        else:
            # Binary search for ck_acc that satisfies sum(w_i) = w_req
            ck_acc = brentq(
                lambda c: weight_sum_for_ck_acc(c) - w_req,
                0.0,
                ck_max - 1e-12,
                xtol=1e-9,
            )
            weights = np.maximum(0.0, (ck_values - ck_acc) / (ck_max - ck_acc))
            w_sum = np.sum(weights)

        return weights, ck_max, ck_acc, w_req, w_sum

    def _whisper_extreme_value_CDF(self, x, weights, betas, sigmas):
        """Compute the extreme-value CDF F(x) = prod_i F_i(x) (Eq. 19) with weighted normal CDFs (Eq. 23).

        Parameters
        ----------
        x : float
            Value at which to evaluate the CDF (opposite-signed bias).
        weights : np.ndarray
            Weight factors w_i for each benchmark (max = 1).
        betas : np.ndarray
            Bias beta_i = k_calc - k_bench for each benchmark.
        sigmas : np.ndarray
            Combined uncertainty sigma_i for each benchmark.

        Returns
        -------
        F : float
            Product CDF value.
        """
        F = 1.0
        for i in range(len(weights)):
            wi = weights[i]
            bi = betas[i]
            si = sigmas[i]
            # F_i(x) = (1 - w_i) + (w_i / 2) * (1 + erf((x + b_i) / sqrt(2 * sigma_i²)))   (Eq. 23)
            Fi = (1.0 - wi) + (wi / 2.0) * (1.0 + math_erf((x + bi) / (si * sqrt(2.0))))
            F *= Fi
        return F

    def _whisper_extreme_value_mean(
        self, weights, betas, sigmas, eps_x=1e-6, eps_int=1e-9
    ):
        """Compute the mean of the extreme-value distribution (Eq. 25) using the trapezoid rule.

        Returns
        -------
        beta_ev : float
            Opposite-signed bias (mean of extreme-value PDF), returned as the bias (sign flipped).
        """
        # Find integration bounds where CDF is below eps_x and above 1 - eps_x
        # Start with a wide range and narrow down
        x_low = -0.2
        while (
            self._whisper_extreme_value_CDF(x_low, weights, betas, sigmas) > eps_x
            and x_low > -2.0
        ):
            x_low -= 0.1
        x_high = 0.2
        while (
            self._whisper_extreme_value_CDF(x_high, weights, betas, sigmas)
            < 1.0 - eps_x
            and x_high < 2.0
        ):
            x_high += 0.1

        # Trapezoid rule integration: integral of x * f(x) dx = integral of x * dF(x)
        # Use integration by parts: integral x*f(x)dx , approximate numerically
        n_points = 1000
        converged = False
        integral_prev = None

        while not converged and n_points <= 1000000:
            xs = np.linspace(x_low, x_high, n_points)
            Fs = np.array(
                [
                    self._whisper_extreme_value_CDF(xi, weights, betas, sigmas)
                    for xi in xs
                ]
            )
            # f(x) = dF/dx, approximate with finite differences
            dF = np.diff(Fs)
            x_mid = 0.5 * (xs[:-1] + xs[1:])
            integral = np.sum(x_mid * dF)

            if integral_prev is not None and abs(integral - integral_prev) < eps_int:
                converged = True
            integral_prev = integral
            n_points *= 2

        # beta = - integral (Eq. 25)
        beta_ev = -integral
        return beta_ev

    @log_exec()
    def calcul_USL_whisper(self, confidence=0.99, w_min=25, w_penalty=100):
        """Whisper extreme-value methodology for USL.

        Parameters
        ----------
        confidence : float
            Confidence level for the extreme-value CDF (default 0.99).
        w_min : float
            Minimum required sample weight (default 25).
        w_penalty : float
            Penalty factor for non-similar benchmarks (default 100).
        """
        # Get benchmark data for non-removed benchmarks
        k_tilde_all, sigma_all = self._get_scaled_k_and_sigma()

        if self.appl_case == None:
            write_and_print(
                f"{2*'    '}Whisper USL = Not calculable (no application case, the Ck weights are undefined)"
            )
            self.USL_whisper = {
                key: None
                for key in [
                    "beta_ev",
                    "Delta_m",
                    "sigma_beta",
                    "m",
                    "m_tilde",
                    "m0",
                    "calculational_margin",
                    "USL",
                    "ck_max",
                    "ck_acc",
                    "w_req",
                    "w_sum",
                    "noncoverage_penalty",
                ]
            }
            self.USL_whisper.update(
                {"N": len(k_tilde_all), "confidence": confidence}
            )
            return self.USL_whisper
        betas_all = np.array(
            [k - 1.0 for k in k_tilde_all]
        )  # bias = k_calc/k_bench - 1

        # Compute Whisper weights based on Ck
        weights, ck_max, ck_acc, w_req, w_sum = self._whisper_benchmark_weights(
            w_min=w_min, w_penalty=w_penalty
        )

        N = len(weights)

        # Compute the unadjusted calculational margin m such that F(m) = q
        # F is the extreme-value CDF
        def F_minus_q(x):
            return (
                self._whisper_extreme_value_CDF(x, weights, betas_all, sigma_all)
                - confidence
            )

        # Find bounds for root finding
        x_low = -0.5
        while F_minus_q(x_low) > 0 and x_low > -2.0:
            x_low -= 0.2
        x_high = 0.5
        while F_minus_q(x_high) < 0 and x_high < 2.0:
            x_high += 0.2

        m_tilde = brentq(F_minus_q, x_low, x_high, xtol=1e-12)

        # Handle noncoverage penalty if sample weight is insufficient
        if w_sum < w_req:
            # Compute m0 : calculational margin with all benchmarks at unit weight
            unit_weights = np.ones(N)

            def F0_minus_q(x):
                return (
                    self._whisper_extreme_value_CDF(
                        x, unit_weights, betas_all, sigma_all
                    )
                    - confidence
                )

            x_low0, x_high0 = -0.5, 0.5
            while F0_minus_q(x_low0) > 0 and x_low0 > -2.0:
                x_low0 -= 0.2
            while F0_minus_q(x_high0) < 0 and x_high0 < 2.0:
                x_high0 += 0.2
            m0 = brentq(F0_minus_q, x_low0, x_high0, xtol=1e-12)

            # Interpolation
            m = m_tilde * (w_sum / w_req) + m0 * (1.0 - w_sum / w_req)
            noncoverage_penalty = m - m_tilde
        else:
            m = m_tilde
            m0 = m_tilde
            noncoverage_penalty = 0.0

        # Compute bias as mean of extreme-value distribution
        beta_ev = self._whisper_extreme_value_mean(weights, betas_all, sigma_all)

        # Nonconservative bias adjustment
        Delta_m = max(0.0, beta_ev)

        # Final calculational margin
        CM = m + Delta_m

        # Bias uncertainty
        sigma_beta = m + beta_ev

        # USL = 1 - CM - MOS
        USL_whisper = 1.0 - CM - self.MOS

        self.USL_whisper = {
            "beta_ev": beta_ev,
            "Delta_m": Delta_m,
            "sigma_beta": sigma_beta,
            "m": m,
            "m_tilde": m_tilde,
            "m0": m0,
            "calculational_margin": CM,
            "USL": USL_whisper,
            "N": N,
            "confidence": confidence,
            "ck_max": ck_max,
            "ck_acc": ck_acc,
            "w_req": w_req,
            "w_sum": w_sum,
            "noncoverage_penalty": noncoverage_penalty,
        }

        write_and_print(
            f"{2*'    '}Whisper USL = {USL_whisper:.5f}  (Calculational margin = {CM:.5f}, β_ev = {beta_ev:.5f}, ck_max = {ck_max:.4f}, N = {N})"
        )

        return self.USL_whisper

    # ============================================================
    #  Trending Method (Single-Sided Lower Tolerance Band)
    #  Linear regression of k_norm vs Ck, with t-test for trend
    #  significance.
    # ============================================================

    @log_exec()
    def calcul_USL_trending(self, confidence=0.95, coverage=0.95):
        """Trending method for USL using single-sided lower tolerance band.
        Performs linear regression of k_norm vs Ck (similarity coefficient) and
        applies the confidence band approach. Includes t-test for trend significance.

        Parameters
        ----------
        confidence : float
            Confidence level for the tolerance band (default 0.95).
        coverage : float
            Proportion of population to be bounded (default 0.95).
        """
        k_tilde, sigma = self._get_scaled_k_and_sigma()
        N = len(k_tilde)

        if N < 3 or self.appl_case == None:
            reason = (
                "no application case, the trending parameter Ck is undefined"
                if self.appl_case == None
                else f"N = {N} < 3, linear regression requires at least 3 points"
            )
            write_and_print(
                f"{2*'    '}Trending USL = Not calculable ({reason})"
            )
            self.USL_trending = {
                "beta_0": None,
                "beta_1": None,
                "beta_x": None,
                "sigma_beta_x": None,
                "S_p": None,
                "sigma_fit": None,
                "sigma_bar": None,
                "S_xx": None,
                "x_bar": None,
                "x_bar_unw": None,
                "F_val": None,
                "population_term": None,
                "k_bar": None,
                "x_eval": None,
                "Delta_m": None,
                "calculational_margin": None,
                "USL": None,
                "N": N,
                "confidence": confidence,
                "coverage": coverage,
                "t_fit": None,
                "t_critical": None,
                "trend_significant": None,
            }
            return self.USL_trending

        # Trending parameter: Ck values for non-removed benchmarks
        x_values = []
        for b in range(len(self.bench_list)):
            if not self.bench_list["REMOVED"][b]:
                x_values.append(self.bench_list["Ck"][b])
        x_values = np.array(x_values)

        # Inverse-variance weights (same weighting scheme as parametric method)
        w = 1.0 / sigma**2
        W = np.sum(w)

        # Weighted means
        k_bar = np.sum(w * k_tilde) / W
        x_bar = np.sum(w * x_values) / W

        # Weighted sum of squares S_xx and cross-product S_kx
        S_xx = np.sum(w * (x_values - x_bar) ** 2) / (W / N)
        S_kx = np.sum(w * (x_values - x_bar) * (k_tilde - k_bar)) / (W / N)

        # Linear fit coefficients: k_fit(x) = beta_0 + beta_1 * x
        beta_1 = S_kx / S_xx if S_xx > 0 else 0.0
        beta_0 = k_bar - beta_1 * x_bar

        # Residuals
        k_fit = beta_0 + beta_1 * x_values
        residuals = k_tilde - k_fit

        # Variance of fit sigma_fit² (scatter around regression line)
        sigma_fit_sq = np.sum(w * residuals**2) / ((N - 2) * W / N)

        # Average total variance sigma_bar² (average individual benchmark uncertainty)
        sigma_bar_sq = N / W

        # Pooled standard deviation S_p = sqrt(sigma_fit² + sigma_bar²)
        S_p = sqrt(sigma_fit_sq + sigma_bar_sq)

        # ---- t-test for trend significance ----
        sigma_fit = sqrt(sigma_fit_sq) if sigma_fit_sq > 0 else 1e-12
        t_fit = abs(beta_1) / (sigma_fit / sqrt(S_xx)) if S_xx > 0 else 0.0
        alpha = 1.0 - confidence
        t_critical = t_dist.ppf(1.0 - alpha / 2.0, df=N - 2)
        trend_significant = bool(t_fit > t_critical)

        # ---- Evaluation point: maximum Ck (most similar benchmark) ----
        x_eval = np.max(x_values)

        # Bias at evaluation point: beta(x) = k_fit(x) - 1
        k_at_x = beta_0 + beta_1 * x_eval
        beta_x = k_at_x - 1.0

        # Nonconservative bias adjustment (Eq. 7)
        Delta_m = max(0.0, beta_x)

        # Bias uncertainty: single-sided lower tolerance band
        # sigma_beta(x) = S_p * ( sqrt(2*F * [1/N + (x-x_bar_unw)²/S_xx]) + z_p * sqrt((N-2)/chi²) )
        # Note: h(x) uses the unweighted (arithmetic) mean of x per CR-6698/VADER convention
        F_val = f_dist.ppf(confidence, dfn=2, dfd=N - 2)
        z_p = norm.ppf(coverage)
        chi2_val = chi2_dist.ppf((1.0 - confidence) / 2, df=N - 2)
        chi2_val = max(chi2_val, 1e-12)  # avoid division by zero

        x_bar_unw = np.mean(x_values)
        prediction_term = (
            sqrt(2.0 * F_val * (1.0 / N + (x_eval - x_bar_unw) ** 2 / S_xx))
            if S_xx > 0
            else sqrt(2.0 * F_val / N)
        )
        population_term = z_p * sqrt((N - 2) / chi2_val)

        sigma_beta_x = S_p * (prediction_term + population_term)

        # Calculational margin (Eq. 15 adapted): CM = -beta(x) + sigma_beta(x) + Delta_m
        CM = -beta_x + sigma_beta_x + Delta_m

        # USL (Eq. 2)
        USL_trending = 1.0 - CM - self.MOS

        self.USL_trending = {
            "beta_0": beta_0,
            "beta_1": beta_1,
            "beta_x": beta_x,
            "sigma_beta_x": sigma_beta_x,
            "S_p": S_p,
            "sigma_fit": sqrt(sigma_fit_sq),
            "sigma_bar": sqrt(sigma_bar_sq),
            "S_xx": S_xx,
            "x_bar": x_bar,
            "x_bar_unw": x_bar_unw,
            "F_val": F_val,
            "population_term": population_term,
            "k_bar": k_bar,
            "x_eval": x_eval,
            "Delta_m": Delta_m,
            "calculational_margin": CM,
            "USL": USL_trending,
            "N": N,
            "confidence": confidence,
            "coverage": coverage,
            "t_fit": t_fit,
            "t_critical": t_critical,
            "trend_significant": trend_significant,
        }

        write_and_print(
            f"{2*'    '}    -> Trending USL = {USL_trending:.5f}  (Calculational margin = {CM:.5f}, β(x={x_eval:.3f}) = {beta_x:.5f}, slope = {beta_1:.5f}, trend {'significant' if trend_significant else 'not significant'}, N = {N})"
        )

        return self.USL_trending

    def export_appl_case_sensi_to_html(self, output_html_path: str = None, show=False):
        """
        Export the sensitivity data of the application case to an interactive HTML file.

        Parameters
        -----------
        output_html_path : str, optional
            Path to save the output HTML file.
        show : bool, optional
            Flag to display the plot. Defaults to False.
        """
        self.appl_case.export_to_html(output_html_path=output_html_path, show=show)

    @log_exec()
    def plot_delta_mu_profiles(
        self,
        output_path: str,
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
        """Export static energy profiles of the ND adjustment.

        ``delta_mu`` is the relative nuclear-data correction
        $({ND}_{post} - {ND}_{prior}) / {ND}_{prior}$ inferred by the
        assimilation.
        """
        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )

        final_iso_reac_list, normalized_input_iso_reac_list = (
            cph.normalize_filter_iso_reac_list(
                reference_iso_reac_list=self.iso_reac_list,
                iso_reac_list=iso_reac_list,
                iso_list=iso_list,
                require_target=True,
            )
        )
        traces_colors, dashed_traces = cph.align_trace_styles(
            final_iso_reac_list=final_iso_reac_list,
            requested_iso_reac_list=normalized_input_iso_reac_list,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
        )
        vector = cph.build_vector_from_decomp(
            decomp_vec=self.delta_mu,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )
        fig = plots.plot_profiles_per_iso_reac(
            vector=vector,
            iso_reac_list=final_iso_reac_list,
            e_bins=self.e_bins,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
            title=title if title else "Relative ND adjustment",
            xaxis_title=xaxis_title,
            yaxis_title=(
                yaxis_title if yaxis_title else "(ND post - ND prior) / ND prior"
            ),
        )

        return cph.export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )

    @log_exec()
    def plot_delta_mu_integrals(
        self,
        output_path: str,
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
        """Export static integral plots of the posterior-minus-prior ND adjustment."""
        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        if nb_top_iso_reac is not None and (
            not isinstance(nb_top_iso_reac, int) or nb_top_iso_reac <= 0
        ):
            raise errors.UserInputError(
                "nb_top_iso_reac must be a strictly positive integer or None"
            )

        final_iso_reac_list, _ = cph.normalize_filter_iso_reac_list(
            reference_iso_reac_list=self.iso_reac_list,
            iso_reac_list=iso_reac_list,
            iso_list=iso_list,
            reac_list=reac_list,
            default_to_all=True,
        )
        if iso_reac_list in [None, []] and iso_list in [None, []]:
            final_iso_reac_list = cph.select_top_iso_reac_pairs_by_vector(
                vector=self.delta_mu,
                candidate_iso_reac_list=final_iso_reac_list,
                full_iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                nb_top_iso_reac=nb_top_iso_reac,
            )
        vector = cph.build_vector_from_decomp(
            decomp_vec=self.delta_mu,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )
        fig = plots.plot_integrals_per_iso_reac(
            vector=vector,
            iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
            title=title if title else "Integral relative ND adjustment",
            xaxis_title=xaxis_title,
            yaxis_title=(
                yaxis_title
                if yaxis_title
                else "Integral of (ND post - ND prior) / ND prior"
            ),
        )

        return cph.export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )

    @log_exec()
    def export_to_html(
        self, output_html_path: str, plotting_unit="pcm", isotopes_to_detail=[]
    ):
        """
        Export the results of the assimilation process to an HTML file.

        Parameters
        -----------
        output_html_path : str
            [Required] Path to save the output HTML file.
        plotting_unit : str, optional
            Unit for the sensitivity coefficients and uncertainty/bias contributions when plotted. Can be "relative" or "pcm". Defaults to "relative".
        isotopes_to_detail : list, optional
            List of isotopes (ID) to provide detailed variances-covariances (as heatmaps) in the HTML outputfile.
        """
        output_html_path = cph.validate_html_output_path(output_html_path)
        if output_html_path is None:
            return None

        if not isinstance(isotopes_to_detail, list):
            isotopes_to_detail = [isotopes_to_detail]

        # --------------------------------
        logo_path = os.path.join(
            os.path.dirname(__file__), "html_outputfile", "Logo.PNG"
        )
        text_intro = ""
        text_intro += f'<div style="display:flex; align-items:center; justify-content:center; gap:20px;"><img src="{logo_path}" width="110" height="110"></div>'
        text_intro += f"<h3><center>{pkg_fullname}</center></h3>"
        if self.validation_methods and self.gllsm :
            text_intro += f"<h2><center><u>Generalized Linear Least-squares and Validation methods results</u></center></h2>"
        elif self.validation_methods :
            text_intro += f"<h2><center><u>Validation methods results</u></center></h2>"
        elif self.gllsm :
            text_intro += f"<h2><center><u>Generalized Linear Least-squares method results</u></center></h2>"
        if self.appl_case != None:
            text_intro += f"<h3>Application case : {self.appl_case.casename}</h3>"
        else:
            text_intro += f"<h3>No application case</h3>"

        # --------------------------------
        validation_str = '<hr width="60%" /><div style="display: block; font-size:14px; padding-left: 80px; padding-right: 80px;">'
        if self.gllsm :
            headers = [
                "Calculated response of application case",
                "ND Uncertainty a priori",
                "ND Uncertainty a posteriori",
                "Application bias population std",
                "Estimated application bias (C<sub>prior</sub> - C<sub>post</sub>)",
                "Calc. Margin (-Bias<sub>appl.</sub> + K x sigma<sub>bias</sub><sup>appl, pop</sup>)",
                "Chi2 a priori ",
                "Chi2 a posteriori",
                "Nb of benchmark cases removed",
                "Energy groups number",
            ]
            headers_b = [
                "<b>" + h.replace("Chi2", "Χ²").replace("sigma", "σ") + ":</b>"
                for h in headers
            ]

            headers_b[3] = (
                f"<b>{plots.create_html_tip('Standard deviation of the bias population across all assimilated benchmarks. Reflects the dispersion of individual benchmark biases around the mean GLLSM bias estimate.')}"
                f"Application bias population std:</b>"
            )

            if self.appl_case != None:
                results = [
                    f"{self.appl_case.resp_calc} +/- {self.appl_case.sigma_resp_calc}",
                    f"{int(round(self.prior_uncertainty.value))} pcm",
                    f"{int(round(self.post_uncertainty.value))} pcm",
                    f"{int(round(self.bias_std*self.appl_case.resp_calc*1e5))} pcm",
                    f"{int(round(self.bias.value))} pcm ",
                    (
                        f"{int(round(self.USL_gllsm['calculational_margin']*1e5))} pcm"
                        if self.USL_gllsm["calculational_margin"] is not None
                        else "N/A (N<2)"
                    ),
                    round(self.prior_chi2, 5),
                    round(self.post_chi2, 5),
                    list(self.bench_list["REMOVED"]).count(True),
                    self.group_nb,
                ]
            else:
                results = [
                    "None",
                    "None",
                    "None",
                    "None",
                    "None",
                    "None",
                    round(self.prior_chi2, 5),
                    round(self.post_chi2, 5),
                    list(self.bench_list["REMOVED"]).count(True),
                    self.group_nb,
                ]

            table_res = plots.create_html_table(headers=[], lines=[headers_b, results])
            appl_casename = (
                self.appl_case.casename
                if self.appl_case != None
                else "No application case"
            )
            write_and_print(
                "\n"
                + tabulate(
                    np.array(
                        [["Casename", *headers], [appl_casename, *results]]
                    ).T
                )
            )

            usl_gllsm_CM = self.USL_gllsm["calculational_margin"]
            usl_gllsm_K = self.USL_gllsm["K"]
            usl_gllsm_p = self.USL_gllsm["coverage"]
            usl_gllsm_q = self.USL_gllsm["confidence"]
            if self.post_chi2 < 1.2:

                validation_str += f"The adjustment shows an <u>acceptable consistency</u> among the benchmark biases (Χ² a posteriori : {self.post_chi2:.2f} < 1.2).<br>"
                if self.appl_case == None:
                    validation_str += "No application case: GLLSM USL not calculated.<br>\n"
                elif usl_gllsm_CM is not None and usl_gllsm_K is not None:
                    resp_threshold_2 = (
                        self.appl_case.resp_calc
                        + (self.bias.value / 1e5)
                        + (2 * self.bias_std)
                    )
                    validation_str += f"With a coverage parameter K<sub>{usl_gllsm_p*1E2:.0f}/{usl_gllsm_q*1E2:.0f}</sub> of {usl_gllsm_K:.2f} ({usl_gllsm_q*1E2:.0f}% quantile of noncentral t-distribution), there is <u>{usl_gllsm_q*1E2:.0f}% confidence that at least {usl_gllsm_p*1E2:.0f}% of the population of the application responses satisfy:</u><br>\n<b>RESPONSE < Resp<sup>calc</sup> + CM = {self.appl_case.resp_calc + usl_gllsm_CM:.5f} </b><br>\n\
                    For a conservative coverage parameter K of 2: RESPONSE < {resp_threshold_2:.5f}\n"
                else:
                    validation_str += (
                        "GLLSM USL not calculable (insufficient benchmarks N < 2).<br>\n"
                    )
            else:
                validation_str += f"The adjustment shows a poor consistency among the benchmark biases (Χ² a priori : {self.prior_chi2:.2f} > 1.2).<br>Consider checking your covariance data, or increasing your targetted chi2 threshold to remove more inconsistent benchmarks from the assimilation process.\n"
            validation_str += "</div><hr width='60%' />"
        else :
            headers = [
                "Calculated response of application case",
                "ND Uncertainty a priori",
                "Energy groups number",
            ]           
            if self.appl_case != None:
                results = [
                    f"{self.appl_case.resp_calc} +/- {self.appl_case.sigma_resp_calc}",
                    f"{int(round(self.prior_uncertainty.value))} pcm",
                    self.group_nb,
                ]
            else:
                results = [
                    "None",
                    "None",
                    self.group_nb,
                ]
            table_res = plots.create_html_table(headers=[], lines=[headers, results])
            write_and_print(
                "\n"
                + tabulate(
                    np.array(
                        [
                            ["Casename", *headers],
                            [
                                (
                                    self.appl_case.casename
                                    if self.appl_case != None
                                    else "No application case"
                                ),
                                *results,
                            ],
                        ]
                    ).T
                )
            )
        # --------------------------------
        # Validation methods results (Parametric, Nonparametric, Trending, Whisper)
        # --------------------------------
        tip = plots.create_html_tip
        validation_str += '<div class="calins-vm" style="display: block; font-size:14px; padding-left: 40px; padding-right: 40px;">'
        validation_str += "<h3>Validation methods</h3>"
        if self.validation_methods :

            # --- Get k_tilde data for figures ---
            k_tilde_fig, sigma_fig = self._get_scaled_k_and_sigma()

            if self.gllsm :
                gllsm = self.USL_gllsm
            else :
                gllsm = None
            pr = self.USL_parametric
            npr = self.USL_nonparametric
            wr = self.USL_whisper
            tr = self.USL_trending
            # Whisper and trending need the application/benchmarks Ck
            has_ck = self.appl_case != None
            no_appl_str = "<span style='color:red'>N/A (no application case)</span>"


            summary_labels = []
            summary_values = []
            # --- Summary comparison table ---
            if self.gllsm :
                p_pct = f"{usl_gllsm_p*1E2:.0f}"
                q_pct = f"{usl_gllsm_q*1E2:.0f}"
                summary_labels.append(
                    f"{tip('Bias and uncertainty from the GLLS adjustment. The coverage factor K<sub>' + p_pct + '/' + q_pct + '</sub> ensures with ' + q_pct + '% confidence that ' + p_pct + '% of the population is bounded.')}GLLSM (K<sub>{usl_gllsm_p*1E2:.0f}/{usl_gllsm_q*1E2:.0f}</sub>)"
                )
                summary_values.append(
                    f"{gllsm['calculational_margin']*1E5:.0f} pcm"
                    if gllsm["calculational_margin"] is not None
                    else "<span style='color:red'>N/A (N&lt;2)</span>"
                )
            
            summary_labels.append(
                f"{tip('Assumes C/E values follow a normal distribution. Uses a weighted mean bias and a tolerance factor κ from the noncentral t-distribution.')}Parametric"
            )
            summary_values.append(
                (
                    f"{pr['calculational_margin']*1E5:.0f} pcm"
                    if pr["calculational_margin"] is not None
                    else "<span style='color:red'>N/A (N&lt;2)</span>"
                ))
            
            if npr["USL"] is not None:
                summary_labels.append(
                    f"{tip('Distribution-free method based on the worst-case (minimum) C/E. No normality assumption required. Requires enough benchmarks for statistical confidence.')}Nonparametric"
                )
                summary_values.append(f"{npr['calculational_margin']*1E5:.0f} pcm")
            else:
                summary_labels.append(
                    f"{tip('Distribution-free method. Cannot compute: insufficient benchmarks (CNP ≤ 0.4).')}Nonparametric"
                )
                summary_values.append(
                    "<span style='color:red'>Additional data needed</span>"
                )

            summary_labels.append(
                f"{tip('Extreme-value method. Uses Ck-weighted benchmark contributions and the product of individual CDFs to bound the worst-case bias.')}Whisper"
            )
            summary_values.append(
                f"{wr['calculational_margin']*1E5:.0f} pcm" if has_ck else no_appl_str
            )

            if not has_ck:
                summary_labels.append(
                    f"{tip('Linear regression of C/E vs Ck. Cannot compute without an application case.')}Trending"
                )
                summary_values.append(no_appl_str)
            elif tr["USL"] is not None:
                summary_labels.append(
                    f"{tip('Linear regression of C/E vs Ck. Tests for a statistically significant trend and applies a single-sided lower tolerance band at the evaluation point.')}Trending"
                )
                summary_values.append(f"{tr['calculational_margin']*1E5:.0f} pcm")
            else:
                summary_labels.append(
                    f"{tip('Linear trending method. Cannot compute: insufficient benchmarks (N < 3).')}Trending"
                )
                summary_values.append(
                    "<span style='color:red'>Additional data needed</span>"
                )

            validation_str += "<h4>Summary comparison</h4>"
            validation_str += plots.create_html_table(
                headers=[
                    "Method",
                    f"{tip('Calculational Margin (CM) is a penalty applied to keff=1 to define the USL. It accounts for the computational bias, its uncertainty, and any additional margins. USL = 1 − CM − MOS.')}Calculational Margin",
                ],
                lines=[summary_labels, summary_values],
                table_attrs="border='1' cellpadding='6' cellspacing='0' style='border-collapse:collapse; font-size:14px; text-align:center;'",
                header_style="background:#809684; color:white;",
                centered=False,
            )

            biases_all = k_tilde_fig - 1.0

            # --- Figure 1: Parametric (1D strip, compact) ---
            fig_param = go.Figure()
            fig_param.add_trace(
                go.Scatter(
                    x=biases_all,
                    y=[0] * len(biases_all),
                    mode="markers",
                    marker=dict(size=6, color="#4C78A8", opacity=0.7),
                    name="Benchmark biases",
                )
            )
            if pr["beta"] is not None:
                fig_param.add_vline(
                    x=pr["beta"],
                    line=dict(color="#E45756", width=2, dash="solid"),
                    annotation_text="β̄",
                    annotation_position="top left",
                    annotation=dict(font_size=10),
                )
            if pr["calculational_margin"] is not None:
                fig_param.add_vline(
                    x=-pr["calculational_margin"],
                    line=dict(color="#54A24B", width=2, dash="dash"),
                    annotation_text="−CM",
                    annotation_position="top right",
                    annotation=dict(font_size=10),
                )
            if pr["kappa"] is not None and pr["sigma_beta"] is not None:
                fig_param.add_vrect(
                    x0=pr["beta"] - pr["kappa"] * pr["sigma_beta"],
                    x1=pr["beta"] + pr["kappa"] * pr["sigma_beta"],
                    fillcolor="#E45756",
                    opacity=0.1,
                    line_width=0,
                    annotation_text="κσ<sub>β</sub>",
                    annotation_position="top left",
                    annotation=dict(font_size=9),
                )
            fig_param.update_layout(
                width=300,
                height=100,
                margin=dict(l=5, r=5, t=20, b=25),
                showlegend=False,
                template="plotly_white",
                xaxis=dict(
                    title=dict(text="Bias (k̃-1)", font=dict(size=9)),
                    tickfont=dict(size=8),
                    zeroline=True,
                    zerolinecolor="grey",
                    zerolinewidth=1,
                ),
                yaxis=dict(visible=False, range=[-0.5, 0.5]),
            )
            html_fig_param = fig_param.to_html(
                full_html=False,
                include_plotlyjs=plotlyjs_fig_include,
                config={"displayModeBar": False},
            )

            # --- Figure 2: Nonparametric (1D strip, compact) ---
            fig_nparam = go.Figure()
            fig_nparam.add_trace(
                go.Scatter(
                    x=biases_all,
                    y=[0] * len(biases_all),
                    mode="markers",
                    marker=dict(size=6, color="#4C78A8", opacity=0.7),
                    name="Benchmark biases",
                )
            )
            fig_nparam.add_vline(
                x=npr["beta"],
                line=dict(color="#E45756", width=2, dash="solid"),
                annotation_text="β (min)",
                annotation_position="top left",
                annotation=dict(font_size=10),
            )
            if npr["calculational_margin"] is not None:
                fig_nparam.add_vline(
                    x=-npr["calculational_margin"],
                    line=dict(color="#54A24B", width=2, dash="dash"),
                    annotation_text="−CM",
                    annotation_position="top right",
                    annotation=dict(font_size=10),
                )
            fig_nparam.add_vrect(
                x0=npr["beta"] - npr["sigma_beta"],
                x1=npr["beta"] + npr["sigma_beta"],
                fillcolor="#E45756",
                opacity=0.1,
                line_width=0,
                annotation_text=f"n<sub>σ</sub>·σ",
                annotation_position="top left",
                annotation=dict(font_size=9),
            )
            fig_nparam.update_layout(
                width=300,
                height=100,
                margin=dict(l=5, r=5, t=20, b=25),
                showlegend=False,
                template="plotly_white",
                xaxis=dict(
                    title=dict(text="Bias (k̃-1)", font=dict(size=9)),
                    tickfont=dict(size=8),
                    zeroline=True,
                    zerolinecolor="grey",
                    zerolinewidth=1,
                ),
                yaxis=dict(visible=False, range=[-0.5, 0.5]),
            )
            html_fig_nparam = fig_nparam.to_html(
                full_html=False,
                include_plotlyjs=plotlyjs_fig_include,
                config={"displayModeBar": False},
            )

            # --- Figure 3: Whisper (Ck vs bias, 2D) ---
            html_fig_whisper = ""
            if has_ck:
                fig_whisper = go.Figure()
                ck_plot = []
                bias_plot = []
                for b in range(len(self.bench_list)):
                    if not self.bench_list["REMOVED"][b]:
                        ck_plot.append(self.bench_list["Ck"][b])
                        bias_plot.append(k_tilde_fig[len(ck_plot) - 1] - 1.0)
                ck_plot = np.array(ck_plot)
                bias_plot = np.array(bias_plot)
                fig_whisper.add_trace(
                    go.Scatter(
                        x=ck_plot,
                        y=bias_plot,
                        mode="markers",
                        marker=dict(size=6, color="#4C78A8", opacity=0.7),
                        name="Benchmarks",
                    )
                )
                fig_whisper.add_hline(
                    y=wr["beta_ev"],
                    line=dict(color="#E45756", width=2, dash="solid"),
                    annotation_text="β<sub>ev</sub>",
                    annotation_position="bottom right",
                    annotation=dict(font_size=9),
                )
                fig_whisper.add_hline(
                    y=-wr["calculational_margin"],
                    line=dict(color="#54A24B", width=2, dash="dash"),
                    annotation_text="−CM",
                    annotation_position="top right",
                    annotation=dict(font_size=9),
                )
                fig_whisper.add_hrect(
                    y0=wr["beta_ev"] - wr["sigma_beta"],
                    y1=wr["beta_ev"] + wr["sigma_beta"],
                    fillcolor="#E45756",
                    opacity=0.1,
                    line_width=0,
                    annotation_text="σ<sub>β</sub>",
                    annotation_position="top left",
                    annotation=dict(font_size=9),
                )
                fig_whisper.add_vline(
                    x=wr["ck_acc"],
                    line=dict(color="#F58518", width=1.5, dash="dot"),
                    annotation_text="c<sub>k,acc</sub>",
                    annotation_position="top left",
                    annotation=dict(font_size=9),
                )
                fig_whisper.add_hline(
                    y=0, line=dict(color="grey", width=0.5, dash="solid")
                )
                fig_whisper.update_layout(
                    width=300,
                    height=200,
                    margin=dict(l=40, r=5, t=20, b=30),
                    showlegend=False,
                    template="plotly_white",
                    xaxis=dict(
                        title=dict(text="C<sub>k</sub>", font=dict(size=9)),
                        tickfont=dict(size=8),
                    ),
                    yaxis=dict(
                        title=dict(text="Bias (k̃-1)", font=dict(size=9)),
                        tickfont=dict(size=8),
                    ),
                )
                html_fig_whisper = fig_whisper.to_html(
                    full_html=False,
                    include_plotlyjs=plotlyjs_fig_include,
                    config={"displayModeBar": False},
                )

            # ========== Build HTML: 3-column flex layout, each column = table then graph ==========
            vm_table_attrs = "border='1' cellpadding='3' cellspacing='0' style='border-collapse:collapse; font-size:11px; width:100%;'"

            # --- Column 1: Parametric data ---
            param_labels = [
                f"{tip('Number of non-removed benchmark cases used in the analysis.')}N benchmarks",
                f"{tip('Inverse-variance weighted mean of k̃ᵢ = Cᵢ/Eᵢ across all benchmarks. Weights are wᵢ = 1/σᵢ².')}Weighted mean k̄",
                f"{tip('Average computational bias: β = k̄ − 1. Negative means calculations underpredict experiments on average.')}Bias β",
                f"{tip('Non-conservative bias adjustment: Δm = max(0, β). Adds a penalty when the average bias is positive (non-conservative).')}Noncons. bias adj. Δ<sub>m</sub>",
                f"{tip('Pooled standard deviation combining the scatter of k̃ values (s_k) and the average individual uncertainty (σ̄_k): σ_β = √(s_k² + σ̄_k²).')}Pooled std σ<sub>β</sub>",
                f"{tip('Single-sided tolerance factor from the noncentral t-distribution. Ensures that the coverage fraction of the population is bounded at the given confidence level. κ = t_q(ν, δ) / √N.')}Tolerance factor κ ({pr['coverage']}/{pr['confidence']})",
                f"{tip('Total calculational margin: CM = −β + κ·σ_β + Δm. Represents the penalty to apply to keff = 1.')}<b>Calc. Margin = -β + κσ<sub>β</sub> + Δ<sub>m</sub> </b>",
                f"{tip('Upper Subcritical Limit: the maximum acceptable keff. USL = 1 − MOS − CM, where MOS is the administrative Margin of Subcriticality.')}<b>USL = 1 - {self.MOS} - CM</b>",
            ]
            param_values = [
                f"{pr['N']}",
                f"{pr['k_bar']:.6f}" if pr["k_bar"] is not None else "N/A",
                f"{pr['beta']:.6f}" if pr["beta"] is not None else "N/A",
                f"{pr['Delta_m']:.6f}" if pr["Delta_m"] is not None else "N/A",
                (
                    f"{pr['sigma_beta']:.6f}"
                    if pr["sigma_beta"] is not None
                    else "N/A (N&lt;2)"
                ),
                f"{pr['kappa']:.4f}" if pr["kappa"] is not None else "N/A (N&lt;2)",
                (
                    f"<b>{pr['calculational_margin']:.5f}</b>"
                    if pr["calculational_margin"] is not None
                    else "<b>N/A (N&lt;2)</b>"
                ),
                (
                    f"<b>{pr['USL']:.5f}</b>"
                    if pr["USL"] is not None
                    else "<b>N/A (N&lt;2)</b>"
                ),
            ]
            if pr["normality_passed"] is not None:
                sw_color = "green" if pr["normality_passed"] else "red"
                sw_text = "PASSED" if pr["normality_passed"] else "FAILED"
                param_labels.append(
                    f"{tip('The parametric method assumes the k̃ values are normally distributed. The Shapiro-Wilk test checks this hypothesis. FAILED (p < 0.05) means the normality assumption may not hold and results should be used with caution.')}Shapiro-Wilk"
                )
                param_values.append(
                    f"<span style='color:{sw_color}'>{sw_text} (p={pr['shapiro_pvalue']:.4f})</span>"
                )

            # --- Column 2: Nonparametric data ---
            nparam_labels = [
                f"{tip('Number of non-removed benchmark cases used in the analysis.')}N benchmarks",
                f"{tip('The minimum scaled multiplication factor k̃ = C/E among all benchmarks. This worst-case benchmark drives the nonparametric bias estimate.')}Min k̃ (worst case)",
                f"{tip('Bias from the worst-case benchmark: β = k̃_min − 1. Uses the most conservative single data point.')}Bias β = k̃<sub>min</sub> - 1",
                f"{tip('Non-conservative bias adjustment: Δm = max(0, β). Adds a penalty when the worst-case bias is positive.')}Noncons. bias adj. Δ<sub>m</sub>",
                f"{tip('Combined experimental + calculational uncertainty of the worst-case benchmark: σ = √(σ_exp² + σ_calc²).')}σ worst-case",
                f"{tip('Bias uncertainty = n_σ × σ_worst. The multiplier n_σ (default 1.645 ≈ 95% one-sided confidence) expands the worst-case uncertainty.')}Bias unc. = {npr['n_sigma']}×σ",
                f"{tip('Nonparametric confidence level: C_NP = 1 − coverage^N. Probability that the minimum of N samples bounds at least the coverage fraction of the population.')}Confidence level C<sub>NP</sub> (coverage={npr['coverage']})",
            ]
            nparam_values = [
                f"{npr['N']}",
                f"{npr['min_k_tilde']:.6f}",
                f"{npr['beta']:.6f}",
                f"{npr['Delta_m']:.6f}",
                f"{npr['sigma_worst']:.6f}",
                f"{npr['sigma_beta']:.6f}",
                f"{npr['CNP']:.6f}",
            ]
            if npr["m_NP"] is not None:
                nparam_labels.extend(
                    [
                        f"{tip('Additional margin based on C_NP. Compensates for limited confidence when few benchmarks are available. Ranges from 0 (C_NP > 0.9) to 0.05 (C_NP > 0.4).')}Additional nonparam. margin m<sub>NP</sub>",
                        f"{tip('Total calculational margin combining the worst-case bias, its expanded uncertainty, and the nonparametric penalty.')}<b>Calc. Margin = -β + {npr['n_sigma']}×σ + m<sub>NP</sub> </b>",
                        f"{tip('Upper Subcritical Limit = 1 − MOS − CM.')}<b>USL = 1 - {self.MOS} - CM</b>",
                    ]
                )
                nparam_values.extend(
                    [
                        f"{npr['m_NP']:.3f}",
                        f"<b>{npr['calculational_margin']:.5f}</b>",
                        f"<b>{npr['USL']:.5f}</b>",
                    ]
                )
            else:
                nparam_labels.append(
                    f"<span style='color:red'>{tip('When C_NP ≤ 0.4, there are too few benchmarks for the nonparametric method to provide meaningful confidence bounds. Add more benchmarks.')}C<sub>NP</sub> ≤ 0.4</span>"
                )
                nparam_values.append(
                    "<span style='color:red'>Additional data needed</span>"
                )

            # --- Column 3: Whisper data ---
            whisper_labels, whisper_values = [], []
            if has_ck:
                whisper_labels = [
                    f"{tip('Number of non-removed benchmark cases used in the analysis.')}N benchmarks",
                    f"{tip('Maximum Ck similarity coefficient between the application case and any benchmark. Higher values indicate better coverage.')}Max c<sub>k</sub>",
                    f"{tip('Acceptance Ck threshold: only benchmarks with Ck > c_k,acc receive nonzero weight. Determined so that the sum of weights equals w_req.')}c<sub>k,acc</sub>",
                    f"{tip('Required total sample weight: w_req = w_min + w_penalty × (1 − ck_max). Increases when the most similar benchmark is not perfectly similar.')}w<sub>req</sub>",
                    f"{tip('Actual sum of benchmark weights. If w_sum < w_req, a noncoverage penalty is applied because the benchmark suite does not provide sufficient coverage.')}w<sub>sum</sub>",
                    f"{tip('Bias from the extreme-value distribution mean. Computed as the expectation of the product-CDF, accounting for the Ck-weighted contribution of each benchmark.')}β<sub>ev</sub>",
                    f"{tip('Non-conservative bias adjustment: Δm = max(0, β_ev). Penalty when the extreme-value mean bias is positive.')}Noncons. bias adj. Δ<sub>m</sub>",
                    f"{tip('Unadjusted calculational margin: value m̃ such that the extreme-value CDF F(m̃) = q. This is the raw margin before noncoverage penalty.')}Unadj. Calc. Margin (m̃, q={wr['confidence']})",
                ]
                whisper_values = [
                    f"{wr['N']}",
                    f"{wr['ck_max']:.4f}",
                    f"{wr['ck_acc']:.4f}",
                    f"{wr['w_req']:.2f}",
                    f"{wr['w_sum']:.2f}",
                    f"{wr['beta_ev']:.6f}",
                    f"{wr['Delta_m']:.6f}",
                    f"{wr['m_tilde']:.5f}",
                ]
                if wr["noncoverage_penalty"] > 0:
                    whisper_labels.extend(
                        [
                            f"{tip('Noncoverage penalty applied when w_sum < w_req. The margin is interpolated between m̃ (partial-weight) and m₀ (unit-weight): m = m̃·(w_sum/w_req) + m₀·(1 − w_sum/w_req).')}Noncov. penalty",
                            f"{tip('Bounding margin computed with all benchmarks at unit weight (worst-case assumption). Used in the noncoverage penalty interpolation.')}Bounding Calc. Margin m<sub>0</sub>",
                        ]
                    )
                    whisper_values.extend(
                        [f"{wr['noncoverage_penalty']:.5f}", f"{wr['m0']:.5f}"]
                    )
                whisper_labels.extend(
                    [
                        f"{tip('Bias uncertainty for the extreme-value method: σ_β = m + β_ev. Measures the spread between the margin and the mean bias.')}σ<sub>β</sub>",
                        f"{tip('Final calculational margin: CM = m + Δm, where m is the (possibly penalty-adjusted) extreme-value margin.')}<b>Calc. Margin = m + Δ<sub>m</sub></b>",
                        f"{tip('Upper Subcritical Limit = 1 − MOS − CM.')}<b>USL = 1 - {self.MOS} - CM</b>",
                    ]
                )
                whisper_values.extend(
                    [
                        f"{wr['sigma_beta']:.6f}",
                        f"<b>{wr['calculational_margin']:.5f}</b>",
                        f"<b>{wr['USL']:.5f}</b>",
                    ]
                )

            # --- Column 4: Trending data ---
            trend_labels = [
                f"{tip('Number of non-removed benchmark cases used in the analysis.')}N benchmarks",
            ]
            trend_values = [
                f"{tr['N']}",
            ]
            if tr["USL"] is not None:
                trend_labels.extend(
                    [
                        f"{tip('Evaluation point: the Ck value at which bias and uncertainty are evaluated. Defaults to the maximum Ck (most similar benchmark).')}Evaluation C<sub>k</sub>",
                        f"{tip('Intercept of the linear regression fit: k̃ = β₀ + β₁·Ck.')}Intercept β<sub>0</sub>",
                        f"{tip('Slope of the linear regression fit. Indicates the rate of change of k̃ with Ck.')}Slope β<sub>1</sub>",
                        f"{tip('Bias at the evaluation point: β(x) = k_fit(x) − 1.')}Bias β(x<sub>eval</sub>)",
                        f"{tip('Non-conservative bias adjustment: Δm = max(0, β). Adds a penalty when the bias at the evaluation point is positive.')}Noncons. bias adj. Δ<sub>m</sub>",
                        f"{tip('Pooled standard deviation combining the regression fit scatter (σ_fit) and the average individual uncertainty (σ̄): S_p = √(σ_fit² + σ̄²).')}Pooled std S<sub>p</sub>",
                        f"{tip('Bias uncertainty from the single-sided lower tolerance band evaluated at x_eval. Accounts for regression uncertainty and population coverage.')}Bias unc. σ<sub>β</sub>(x<sub>eval</sub>)",
                        f"{tip('Total calculational margin: CM = −β(x) + σ_β(x) + Δm.')}<b>Calc. Margin</b>",
                        f"{tip('Upper Subcritical Limit = 1 − MOS − CM.')}<b>USL = 1 - {self.MOS} - CM</b>",
                    ]
                )
                trend_values.extend(
                    [
                        f"{tr['x_eval']:.4f}",
                        f"{tr['beta_0']:.6f}",
                        f"{tr['beta_1']:.6f}",
                        f"{tr['beta_x']:.6f}",
                        f"{tr['Delta_m']:.6f}",
                        f"{tr['S_p']:.6f}",
                        f"{tr['sigma_beta_x']:.6f}",
                        f"<b>{tr['calculational_margin']:.5f}</b>",
                        f"<b>{tr['USL']:.5f}</b>",
                    ]
                )
                # t-test for trend significance
                t_color = "green" if tr["trend_significant"] else "orange"
                t_text = "SIGNIFICANT" if tr["trend_significant"] else "NOT SIGNIFICANT"
                trend_labels.append(
                    f"{tip('Student t-test for trend significance. Tests if the linear slope β₁ is statistically different from zero. NOT SIGNIFICANT means no detectable linear trend in the data vs Ck.')}Trend t-test"
                )
                trend_values.append(
                    f"<span style='color:{t_color}'>{t_text} (t={tr['t_fit']:.3f}, t<sub>crit</sub>={tr['t_critical']:.3f})</span>"
                )
            else:
                trend_labels.append(
                    f"<span style='color:red'>{tip('Linear regression requires at least 3 data points.')}N < 3</span>"
                )
                trend_values.append("<span style='color:red'>Additional data needed</span>")

            # Trending figure: large scatter of k̃ vs Ck + regression line + tolerance band + USL
            ck_fig = np.array(
                [
                    self.bench_list["Ck"][b]
                    for b in range(len(self.bench_list))
                    if not self.bench_list["REMOVED"][b]
                ]
            )
            fig_trend = go.Figure()
            # Data points with error bars (±σ)
            fig_trend.add_trace(
                go.Scatter(
                    x=ck_fig,
                    y=k_tilde_fig,
                    mode="markers",
                    error_y=dict(
                        type="data",
                        array=sigma_fig,
                        visible=True,
                        thickness=1,
                        width=3,
                        color="rgba(76,120,168,0.5)",
                    ),
                    marker=dict(size=5, color="#4C78A8"),
                    name="k̃ values",
                )
            )
            if tr["USL"] is not None:
                # Regression line k(x)
                x_line = np.linspace(np.min(ck_fig), np.max(ck_fig), 100)
                y_kfit = tr["beta_0"] + tr["beta_1"] * x_line
                fig_trend.add_trace(
                    go.Scatter(
                        x=x_line,
                        y=y_kfit,
                        mode="lines",
                        line=dict(color="#4C78A8", width=2),
                        name="k(x)",
                    )
                )

                # Position-dependent tolerance band: k(x) - w(x), same formula as calcul_USL_trending
                # w(x) = S_p * ( sqrt(2*F * [1/N + (x-x_bar_unw)²/S_xx]) + z_p * sqrt((N-2)/chi²) )
                w_x = np.array(
                    [
                        (
                            tr["S_p"]
                            * (
                                sqrt(
                                    2.0
                                    * tr["F_val"]
                                    * (
                                        1.0 / tr["N"]
                                        + (xi - tr["x_bar_unw"]) ** 2 / tr["S_xx"]
                                    )
                                )
                                + tr["population_term"]
                            )
                            if tr["S_xx"] > 0
                            else tr["sigma_beta_x"]
                        )
                        for xi in x_line
                    ]
                )
                y_lower_band = y_kfit - w_x
                fig_trend.add_trace(
                    go.Scatter(
                        x=x_line,
                        y=y_lower_band,
                        mode="lines",
                        line=dict(color="#F58518", width=2),
                        name="k(x) − w(x)",
                    )
                )

                # Constant W = max(w) over the data range (USL1 approach)
                W_const = np.max(w_x)
                y_usl1 = y_kfit - W_const
                fig_trend.add_trace(
                    go.Scatter(
                        x=x_line,
                        y=y_usl1,
                        mode="lines",
                        line=dict(color="#E45756", width=2, dash="dash"),
                        name="k(x) − W",
                    )
                )

                # USL = k(x) - W - admin_margin (final USL line)
                y_usl_final = y_kfit - W_const - self.MOS
                fig_trend.add_trace(
                    go.Scatter(
                        x=x_line,
                        y=y_usl_final,
                        mode="lines",
                        line=dict(color="#54A24B", width=2.5),
                        name=f"USL (MOS={self.MOS})",
                    )
                )

                # Horizontal reference line at k̃ = 1
                fig_trend.add_hline(y=1.0, line=dict(color="grey", width=0.8, dash="solid"))

            fig_trend.update_layout(
                width=650,
                height=350,
                margin=dict(l=50, r=20, t=30, b=45),
                showlegend=True,
                legend=dict(
                    orientation="h",
                    yanchor="bottom",
                    y=1.01,
                    xanchor="left",
                    x=0,
                    font=dict(size=10),
                ),
                template="plotly_white",
                xaxis=dict(
                    title=dict(
                        text="Trending Parameter, C<sub>k</sub>", font=dict(size=11)
                    ),
                    tickfont=dict(size=10),
                ),
                yaxis=dict(
                    title=dict(text="k̃ = C/E", font=dict(size=11)), tickfont=dict(size=10)
                ),
            )
            html_fig_trend = fig_trend.to_html(
                full_html=False,
                include_plotlyjs=plotlyjs_fig_include,
                config={"displayModeBar": False},
            )

            # Outer flex row
            validation_str += "<div style='display:flex; flex-wrap:wrap; gap:12px; align-items:flex-start;'>"

            validation_str += "<div style='flex:1; min-width:280px; display:flex; flex-direction:column; align-items:flex-start; padding:0 8px;'>"
            validation_str += "<h4 style='font-size:13px;'>1. Parametric Method</h4>"
            validation_str += plots.create_html_table(
                lines=[param_labels, param_values],
                table_attrs=vm_table_attrs,
                centered=False,
            )
            validation_str += "<div style='margin-top:6px;'>" + html_fig_param + "</div>"
            validation_str += "</div>"

            validation_str += "<div style='flex:1; min-width:280px; display:flex; flex-direction:column; align-items:flex-start; padding:0 8px;'>"
            validation_str += "<h4 style='font-size:13px;'>2. Nonparametric Rank-Order</h4>"
            validation_str += plots.create_html_table(
                lines=[nparam_labels, nparam_values],
                table_attrs=vm_table_attrs,
                centered=False,
            )
            validation_str += "<div style='margin-top:6px;'>" + html_fig_nparam + "</div>"
            validation_str += "</div>"

            if has_ck:
                validation_str += "<div style='flex:1; min-width:280px; display:flex; flex-direction:column; align-items:flex-start; padding:0 8px;'>"
                validation_str += "<h4 style='font-size:13px;'>3. Whisper Extreme-Value</h4>"
                validation_str += plots.create_html_table(
                    lines=[whisper_labels, whisper_values],
                    table_attrs=vm_table_attrs,
                    centered=False,
                )
                validation_str += "<div style='margin-top:6px;'>" + html_fig_whisper + "</div>"
                validation_str += "</div>"

            # Close outer flex row (parametric + nonparametric + Whisper)
            validation_str += "</div>"

            if has_ck:
                # --- Trending section: full-width below, table + large figure side by side ---
                validation_str += (
                    "<h4 style='font-size:13px; margin-top:18px;'>4. Linear Trending</h4>"
                )
                validation_str += "<div style='display:flex; flex-wrap:wrap; gap:16px; align-items:flex-start;'>"
                validation_str += "<div style='min-width:240px; max-width:300px;'>"
                validation_str += plots.create_html_table(
                    lines=[trend_labels, trend_values],
                    table_attrs=vm_table_attrs,
                    centered=False,
                )
                validation_str += "</div>"
                validation_str += (
                    "<div style='flex:1; min-width:400px;'>" + html_fig_trend + "</div>"
                )
                validation_str += "</div>"
            else:
                validation_str += "<p>No application case: the Whisper and trending methods (based on the application/benchmarks similarity C<sub>k</sub>) are not calculated.</p>"


        elif self.gllsm :
            gllsm = self.USL_gllsm


            summary_labels = []
            summary_values = []
            # --- Summary comparison table ---
            p_pct = f"{usl_gllsm_p*1E2:.0f}"
            q_pct = f"{usl_gllsm_q*1E2:.0f}"
            summary_labels.append(
                f"{tip('Bias and uncertainty from the GLLS adjustment. The coverage factor K<sub>' + p_pct + '/' + q_pct + '</sub> ensures with ' + q_pct + '% confidence that ' + p_pct + '% of the population is bounded.')}GLLSM (K<sub>{usl_gllsm_p*1E2:.0f}/{usl_gllsm_q*1E2:.0f}</sub>)"
            )
            summary_values.append(
                f"{gllsm['calculational_margin']*1E5:.0f} pcm"
                if gllsm["calculational_margin"] is not None
                else "<span style='color:red'>N/A</span>"
            )
            

            validation_str += "<h4>Summary comparison</h4>"
            validation_str += plots.create_html_table(
                headers=[
                    "Method",
                    f"{tip('Calculational Margin (CM) is a penalty applied to keff=1 to define the USL. It accounts for the computational bias, its uncertainty, and any additional margins. USL = 1 − CM − MOS.')}Calculational Margin",
                ],
                lines=[summary_labels, summary_values],
                table_attrs="border='1' cellpadding='6' cellspacing='0' style='border-collapse:collapse; font-size:14px; text-align:center;'",
                header_style="background:#809684; color:white;",
                centered=False,
            )

        validation_str += "</div><hr width='60%' />"

        # --------------------------------
        bench_list_included = self.bench_list[self.bench_list["REMOVED"] == False]
        if self.gllsm :
            bench_list_custom = pd.concat(
                [
                    pd.DataFrame(
                        {
                            "PATH": bench_list_included["PATH"],
                            "C - E (pcm)": bench_list_included["C_PRIOR - E (pcm)"],
                            "PRIOR/POST": "PRIOR",
                            "3SIGMA EXPE+ND (pcm)": 3
                            * np.sqrt(
                                (bench_list_included["SIGMA RESP EXPE"].astype(float) * 1e5)
                                ** 2
                                + bench_list_included["UNC_PRIOR (pcm)"].astype(float) ** 2
                            ),
                        }
                    ),
                    pd.DataFrame(
                        {
                            "PATH": bench_list_included["PATH"],
                            "C - E (pcm)": bench_list_included["C_POST - E (pcm)"],
                            "PRIOR/POST": "POST",
                            "3SIGMA EXPE+ND (pcm)": 3
                            * np.sqrt(
                                (bench_list_included["SIGMA RESP EXPE"].astype(float) * 1e5)
                                ** 2
                                + bench_list_included["UNC_POST (pcm)"].astype(float) ** 2
                            ),
                        }
                    ),
                ],
                ignore_index=True,
            )
        else :
            bench_list_custom = pd.DataFrame(
                                {
                                    "PATH": bench_list_included["PATH"],
                                    "C - E (pcm)": bench_list_included["C_PRIOR - E (pcm)"],
                                    "PRIOR/POST": "PRIOR",
                                    "3SIGMA EXPE+ND (pcm)": 3
                                    * np.sqrt(
                                        (bench_list_included["SIGMA RESP EXPE"].astype(float) * 1e5)
                                        ** 2
                                        + bench_list_included["UNC_PRIOR (pcm)"].astype(float) ** 2
                                    ),
                                }
                            )

        trace_bias = px.scatter(
            bench_list_custom,
            x="PATH",
            y="C - E (pcm)",
            error_y="3SIGMA EXPE+ND (pcm)",
            color="PRIOR/POST",
            symbol="PRIOR/POST",
            hover_name="PATH",
            title="Benchmark cases bias progression" if self.gllsm else "Benchmark cases bias",
        )
        trace_bias.update_yaxes(title_text="C - E (pcm) (3 sigma=sqrt(expe²+ND²))")
        trace_bias.update_traces(marker_size=8, error_y_thickness=0.5)
        trace_bias.update_xaxes(
            tickvals=bench_list_custom["PATH"],
            ticktext=[os.path.basename(path) for path in bench_list_custom["PATH"]],
        )
        plots.apply_interactive_report_layout(trace_bias, height=800)

        # --------------------------------
        # Experimental correlation matrix heatmap (if provided)
        trace_expe_corr = None
        if self.expe_correlations is not None:
            bench_labels = [os.path.basename(p) for p in self.bench_list["PATH"]]
            trace_expe_corr = go.Figure(
                data=go.Heatmap(
                    z=self.expe_correlations,
                    x=bench_labels,
                    y=bench_labels,
                    colorscale="RdBu_r",
                    zmin=0,
                    zmax=1,
                    text=np.round(self.expe_correlations, 3),
                    texttemplate="%{text}",
                    colorbar=dict(title="\u03c1"),
                )
            )
            trace_expe_corr.update_layout(
                title="Experimental correlation matrix (user-provided)",
                xaxis=dict(tickangle=45),
                yaxis=dict(autorange="reversed"),
            )
            plots.apply_interactive_report_layout(
                trace_expe_corr, width=600, height=600
            )

        # --------------------------------
        headers = [
            "Benchmark cases",
            "Resp expe",
            "Resp calc (prior)",
            "Resp calc (post)",
            "ND uncertainty (prior) (pcm)",
            "ND uncertainty (post) (pcm)",
            "C - E<sub>prior</sub> (pcm)",
            "C - E<sub>post</sub> (pcm)",
            "Chi2 individual",
            "Ck",
        ]
        lines = [
            self.bench_list["PATH"],
            [
                f"{round(x.resp_expe, 5)} +/- {round(x.sigma_resp_expe, 5)}"
                for x in self.bench_cases
            ],
            [
                f"{round(x.resp_calc, 5)} +/- {round(x.sigma_resp_calc, 5)}"
                for x in self.bench_cases
            ],
            [
                (
                    f"{round(x_case.resp_expe - CE_post/1E5, 5)} +/- {round(x_case.sigma_resp_calc, 5)}"
                    if type(CE_post) is not str
                    else None
                )
                for x_case, CE_post in zip(
                    self.bench_cases, self.bench_list["C_POST - E (pcm)"]
                )
            ] if self.gllsm else [None] * len(self.bench_cases),
            [int(round(x)) for x in self.bench_list["UNC_PRIOR (pcm)"]],
            [
                int(round(x)) if type(x) is not str else None
                for x in self.bench_list["UNC_POST (pcm)"]
            ] if self.gllsm else [None] * len(self.bench_cases),
            [int(round(x)) for x in self.bench_list["C_PRIOR - E (pcm)"]],
            [
                int(round(x)) if type(x) is not str else None
                for x in self.bench_list["C_POST - E (pcm)"]
            ] if self.gllsm else [None] * len(self.bench_cases),
            [
                round(chi2, 5) if chi2 != None else None
                for chi2 in self.bench_list["INDIVIDUAL CHI2"]
            ],
            [round(ck, 4) if ck != None else None for ck in self.bench_list["Ck"]],
        ]
        table_bench_fig = plots.create_html_table(
            headers=[h.replace("Chi2", "Χ²") for h in headers],
            lines=lines,
            color_per_lines=[
                "red" if rem else "white" for rem in self.bench_list["REMOVED"]
            ],
        )

        lines[0] = [os.path.basename(p) for p in self.bench_list["PATH"]]
        write_and_print("\n" + tabulate(np.array(lines).T, headers=headers))

        # --------------------------------
        if self.appl_case != None:
            val_factor, unit_str = cph.resolve_plotting_unit(
                plotting_unit=plotting_unit, resp_calc=self.appl_case.resp_calc
            )
            case_vec_per_unit_lethargy = cph.build_lethargy_vector(
                reference_iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                getter=self.appl_case.get_normalized_lethargy_sensitivity,
                fallback_to_zeros=True,
            )
            (
                trace_case_sensi_integrals,
                trace_case_sensi_profiles,
                trace_case_sensi_profiles_lethargy,
            ) = cph.build_interactive_sensitivity_figures(
                vector=self.case_vec,
                lethargy_vector=case_vec_per_unit_lethargy,
                iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                e_bins=self.e_bins,
                factor=val_factor,
                unit_str=unit_str,
                title_prefix="Application case",
            )

            # --------------------------------
            dec_prior_trace_integ, dec_prior_trace = (
                cph.build_interactive_integral_profile_figures(
                    vector=self.prior_uncertainty.decomp_vec,
                    iso_reac_list=self.iso_reac_list,
                    group_nb=self.group_nb,
                    e_bins=self.e_bins,
                    factor=val_factor**2,
                    integral_title="Integral contribution to relative a priori uncertainy² (covariances included)",
                    profile_title="Contribution to relative a priori uncertainy² (covariances included)",
                    integral_yaxis_title=f"Unc² ({unit_str}²) (covariances included)",
                    profile_yaxis_title=f"Unc² ({unit_str}²) (covariances included)",
                )
            )

            # --------------------------------
            (dec_post_trace_integ, dec_post_trace) = (
                cph.build_interactive_integral_profile_figures(
                    vector=self.post_uncertainty.decomp_vec,
                    iso_reac_list=self.iso_reac_list,
                    group_nb=self.group_nb,
                    e_bins=self.e_bins,
                    factor=val_factor**2,
                    integral_title="Integral contribution to relative a posteriori uncertainy² (covariances included)",
                    profile_title="Contribution to relative a posteriori uncertainy² (covariances included)",
                    integral_yaxis_title=f"Unc² ({unit_str}²)",
                    profile_yaxis_title=f"Unc² ({unit_str}²)",
                )
            ) if self.gllsm else (None, None)

            # --------------------------------
            (dec_bias_trace_integ, dec_bias_trace) = (
                cph.build_interactive_integral_profile_figures(
                    vector=self.bias.decomp_vec,
                    iso_reac_list=self.iso_reac_list,
                    group_nb=self.group_nb,
                    e_bins=self.e_bins,
                    factor=val_factor,
                    integral_title="Integral contribution to relative bias",
                    profile_title="Contribution to relative bias",
                    integral_yaxis_title=f"Bias ({unit_str})",
                    profile_yaxis_title=f"Bias ({unit_str})",
                )
            ) if self.gllsm else (None, None)

        # --------------------------------
        trace_cov_prior_integrals, trace_matrix_profiles, trace_matrix_profiles_cov = (
            cph.build_interactive_covariance_figures(
                cov_mat=self.cov_mat,
                iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                e_bins=self.e_bins,
                integral_title="Variances-covariances matrix before assimilation (group-wise integrals - covariances included)",
                profile_title="Variances-covariances matrix before assimilation (diagonal elements)",
                covariance_profile_title="Variances-covariances matrix before assimilation (covariances included)",
                integral_yaxis_title="Unc(%)² (group-wise integral - covariances included)",
                profile_yaxis_title="Unc(%)²",
                covariance_profile_yaxis_title="Unc(%)² (covariances included)",
            )
        )

        (
            trace_cov_delta_integrals,
            trace_matrix_delta_profiles,
            trace_matrix_delta_profiles_cov,
        ) = cph.build_interactive_covariance_figures(
            cov_mat=-1 * self.cov_mat_delta,
            iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
            e_bins=self.e_bins,
            integral_title="Variances-covariances matrix deltas (Cov_post - Cov_prior) after assimilation (group-wise integrals - covariances included)",
            profile_title="Variances-covariances matrix deltas (Cov_post - Cov_prior) after assimilation (diagonal elements)",
            covariance_profile_title="Variances-covariances matrix deltas (Cov_post - Cov_prior) after assimilation (covariances included)",
            integral_yaxis_title="Variance & Covariance (group-wise integral - covariances included)",
            profile_yaxis_title="Unc(%)²",
            covariance_profile_yaxis_title="Unc(%)² (covariances included)",
        ) if self.gllsm else (None, None, None)

        (delta_mu_integrals, delta_mu_profiles) = (
            cph.build_interactive_integral_profile_figures(
                vector=self.delta_mu,
                iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                e_bins=self.e_bins,
                factor=1.0,
                integral_title="Relative ND adjustment (group-wise integrals)",
                profile_title="Relative ND adjustment ",
                integral_yaxis_title="Integral of (ND post - ND prior) / ND prior",
                profile_yaxis_title="(ND post - ND prior) / ND prior",
            )
        ) if self.gllsm else (None, None)
        # --------------------------------
        case_iso_reac = []
        if self.appl_case != None:
            case_iso_reac = [
                (iso, reac) for iso, reac in self.appl_case.iso_reac_list if reac != 1
            ]
        benchs_iso_reac = [
            (iso, reac)
            for b in range(len(self.bench_cases))
            for iso, reac in self.bench_cases[b].iso_reac_list
            if reac != 1 and self.bench_list["REMOVED"][b] == False
        ]
        benchs_iso_reac = list(set(benchs_iso_reac))
        common_iso_reac = list(set(case_iso_reac).union(benchs_iso_reac))

        cov_iso_reac = self.cov_data.iso_reac_list

        iso_str = [
            methods.convert_iso_id_to_string(iso) for iso, reac in common_iso_reac
        ]
        reac_str = [
            methods.reac_trad.get(str(reac), f"REAC_{reac}")
            for iso, reac in common_iso_reac
        ]
        case_present = [(iso, reac) in case_iso_reac for iso, reac in common_iso_reac]
        benchs_present = [
            (iso, reac) in benchs_iso_reac for iso, reac in common_iso_reac
        ]
        cov_present = [
            (
                "added*"
                if (iso, reac) in self.iso_reac_list and (iso, reac) not in cov_iso_reac
                else (iso, reac) in self.iso_reac_list
            )
            for iso, reac in common_iso_reac
        ]
        calc_present = [
            (iso, reac) in self.iso_reac_list for iso, reac in common_iso_reac
        ]

        iso_reac_df = {
            "Isotope": iso_str,
            "Reaction": reac_str,
            "Iso_ID": [iso for iso, reac in common_iso_reac],
            "Reac_ID": [reac for iso, reac in common_iso_reac],
            "Application_case": case_present,
            "Benchmark_cases": benchs_present,
            "Covariance_data": cov_present,
            "Used_in_calculation": calc_present,
        }
        iso_reac_df = pd.DataFrame(iso_reac_df)
        iso_reac_df.sort_values(by=["Isotope", "Reaction"], inplace=True)
        iso_reac_df.reset_index(drop=True, inplace=True)

        fill_colors = [
            "white",
            "white",
            "white",
            "white",
            ["green" if p else "red" for p in iso_reac_df["Application_case"]],
            ["green" if p else "red" for p in iso_reac_df["Benchmark_cases"]],
            [
                "orange" if p == "added*" else "green" if p == True else "red"
                for p in iso_reac_df["Covariance_data"]
            ],
            ["green" if p else "red" for p in iso_reac_df["Used_in_calculation"]],
        ]

        table_iso_reac = go.Figure(
            data=[
                go.Table(
                    header=dict(
                        values=iso_reac_df.columns, fill_color="#809684", align="center"
                    ),
                    cells=dict(
                        values=iso_reac_df.values.T,
                        fill_color=fill_colors,
                        align="center",
                    ),
                )
            ]
        )
        plots.apply_interactive_report_layout(
            table_iso_reac,
            height=None,
            paper_bgcolor="rgba(255, 255, 255, 0.3)",
            margin=dict(l=20, r=20, t=20, b=20),
        )

        # --------------------------------
        valid_gap_str = ""
        valid_gap_dict = {}
        bench_iso_list = set([iso for iso, reac in benchs_iso_reac])

        iso_validation_gap = set(
            [
                iso
                for iso in self.iso_list
                if self.appl_case != None
                and iso in self.appl_case.iso_list
                and iso not in bench_iso_list
            ]
        )
        if len(iso_validation_gap) > 0:
            unc_decomp_gap = self.prior_uncertainty.decomposition.copy()
            unc_decomp_gap = unc_decomp_gap.groupby(["ISO"]).sum().reset_index()
            unc_decomp_gap.sort_values(
                by="CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)",
                inplace=True,
                ascending=False,
            )
            for iso in iso_validation_gap:
                contribs = unc_decomp_gap[unc_decomp_gap["ISO"] == iso][
                    "CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)"
                ].tolist()
                contrib = sum(contribs)
                pos_neg = 1 if contrib >= 0 else -1
                contrib = pos_neg * sqrt(abs(contrib)) * self.appl_case.resp_calc * 1e5
                valid_gap_dict[iso] = contrib
        if valid_gap_dict != {}:
            valid_gap_dict = dict(
                sorted(
                    valid_gap_dict.items(), key=lambda item: abs(item[1]), reverse=True
                )
            )
            valid_gap_tab = plots.create_html_table(
                headers=[
                    "Isotope",
                    "Isotope_ID",
                    "Total uncertainty on the application",
                ],
                lines=[
                    [
                        methods.convert_iso_id_to_string(iso)
                        for iso in valid_gap_dict.keys()
                    ],
                    list(valid_gap_dict.keys()),
                    [f"{v:.0f} pcm" for v in valid_gap_dict.values()],
                ],
            )
            valid_gap_str = '<div style="display: block; font-size:14px; padding-left: 80px; padding-right: 80px;"><u>Validation gaps:</u> the following isotopes are missing from the benchmark cases.<br>'
            valid_gap_str += valid_gap_tab
            valid_gap_str += '<hr width="60%" /></div>'
        else:
            valid_gap_str = '<div style="display: block; font-size:14px; padding-left: 80px; padding-right: 80px;"><u>No validation gap:</u> it seems like all isotopes of the application case (included in the calculation) are covered by at least one benchmark case.<br><hr width="60%" /></div>'

        # --------------------------------
        with open(output_html_path, "a", encoding="utf-8") as f:
            offline_control()
            f.writelines(HTML_intro)
            f.write(text_intro)
            f.write('<div class="calins-vm">')
            f.write(table_res)
            f.write("</div>")
            f.write(validation_str)
            f.write(valid_gap_str)

            if self.appl_case != None:
                f.write(
                    plots.create_html_tabs(
                        [
                            "Benchmark list",
                            "Application case sensitivities",
                            "Uncertainty/Bias decomposition",
                            "Covariances matrix",
                            "Isotopes and reactions",
                        ]
                    )
                )
            else:
                f.write(
                    plots.create_html_tabs(
                        [
                            "Benchmark list",
                            "Covariances matrix",
                            "Isotopes and reactions",
                        ]
                    )
                )

            f.write('<div id="Benchmark list" class="tabcontent">\n')
            f.write(
                f'<section style="background:linear-gradient(#d2978e, white) ; padding: 14px 100px">\n'
                + "<br>\n"
            )
            f.write(
                trace_bias.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            if trace_expe_corr is not None:
                f.write(
                    trace_expe_corr.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
            f.write(table_bench_fig)
            f.write("</section>\n")
            f.write("</div>\n")

            if self.appl_case != None:
                f.write(
                    '<div id="Application case sensitivities" class="tabcontent">\n'
                )
                f.write(
                    f'<section style="background:linear-gradient(#a8b0af, white)">\n'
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
                    + "<br>\n"
                )
                f.write(
                    trace_case_sensi_profiles_lethargy.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                f.write("</section>\n")
                f.write("</div>\n")

                f.write(
                    '<div id="Uncertainty/Bias decomposition" class="tabcontent">\n'
                )
                f.write(
                    f'<section style="background:linear-gradient(#d2ebbb, white)">\n'
                    + "<br>\n"
                )
                f.write(
                    dec_prior_trace_integ.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                f.write(
                    dec_prior_trace.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                if self.gllsm : 
                    f.write(
                        dec_post_trace_integ.to_html(
                            full_html=False, include_plotlyjs=plotlyjs_fig_include
                        )
                        + "<br>\n"
                    )
                    f.write(
                        dec_post_trace.to_html(
                            full_html=False, include_plotlyjs=plotlyjs_fig_include
                        )
                        + "<br>\n"
                    )
                    f.write(
                        dec_bias_trace_integ.to_html(
                            full_html=False, include_plotlyjs=plotlyjs_fig_include
                        )
                        + "<br>\n"
                    )
                    f.write(
                        dec_bias_trace.to_html(
                            full_html=False, include_plotlyjs=plotlyjs_fig_include
                        )
                        + "<br>\n"
                    )
                f.write("</section>\n")
                f.write("</div>\n")

            f.write('<div id="Covariances matrix" class="tabcontent">\n')
            f.write(
                f'<section style="background:linear-gradient(#bcc1d4, white)">\n'
                + "<br>\n"
            )
            f.write(
                trace_cov_prior_integrals.to_html(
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
            if self.gllsm : 
                f.write(
                    trace_cov_delta_integrals.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                f.write(
                    trace_matrix_delta_profiles.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                f.write(
                    trace_matrix_delta_profiles_cov.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                f.write(
                    delta_mu_integrals.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )
                f.write(
                    delta_mu_profiles.to_html(
                        full_html=False, include_plotlyjs=plotlyjs_fig_include
                    )
                    + "<br>\n"
                )

            iso_reac_to_plot = []
            for isotope in isotopes_to_detail:

                if isinstance(isotope, str):
                    try:
                        isotope_id = methods.convert_iso_string_to_id(isotope)
                    except:
                        isotope_id = int(isotope)
                else:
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

                    write_div = False
                    trace_cov_prior_submat, color_scale = plots.plot_submatrix(
                        cov_mat=self.cov_mat,
                        iso_reac_list=self.iso_reac_list,
                        iso_reac_pair_to_plot=(iso_reac_1, iso_reac_2),
                        group_nb=self.group_nb,
                        title="Prior var-covar submatrix",
                    )

                    (trace_cov_delta_submat, color_scale) = plots.plot_submatrix(
                        cov_mat=self.cov_mat_delta,
                        iso_reac_list=self.iso_reac_list,
                        iso_reac_pair_to_plot=(iso_reac_1, iso_reac_2),
                        group_nb=self.group_nb,
                        color_scale=color_scale,
                        title="Var-covar delta submatrix",
                    ) if self.gllsm else (None, None)

                    if trace_cov_prior_submat != None:
                        write_div = True
                        plots.apply_interactive_report_layout(trace_cov_prior_submat)
                        html_plot = trace_cov_prior_submat.to_html(
                            full_html=False, include_plotlyjs=plotlyjs_fig_include
                        )
                        f.write(
                            f'<section style="border: 4px solid #4B0082; border-radius: 25px ; margin:{block_margin}; padding:10">\n'
                        )
                        f.write(html_plot + "<br>\n")

                    if trace_cov_delta_submat != None:
                        plots.apply_interactive_report_layout(trace_cov_delta_submat)

                        html_plot = trace_cov_delta_submat.to_html(
                            full_html=False, include_plotlyjs=plotlyjs_fig_include
                        )
                        if not write_div:
                            f.write(
                                f'<section style="border: 4px solid #4B0082; border-radius: 25px ; margin:{block_margin}; padding:10">\n'
                            )
                        f.write(html_plot + "<br>\n")

                    if trace_cov_delta_submat != None or trace_cov_prior_submat != None:
                        f.write("</section>\n")
            f.write("</section>\n")
            f.write("</div>\n")

            f.write('<div id="Isotopes and reactions" class="tabcontent">\n')
            f.write(
                f'<section style="background:linear-gradient(#809684, white)">\n'
                + "<br>\n"
            )
            f.write(
                f'<h2 style="text-align: center;">Isotopes and reactions in all cases :</h2>'
            )
            f.write(
                table_iso_reac.to_html(
                    full_html=False, include_plotlyjs=plotlyjs_fig_include
                )
                + "<br>\n"
            )
            if "added*" in iso_reac_df["Covariance_data"].values:
                f.write(
                    f"<h4>*added : this isotope-reaction is not present in the covariances data but its natural (int(iso_ID / 1000) * 1000) or rebased state (int(iso / 1000) * 1000 + int(str(iso_ID)[-2:])) was used instead.</h4>"
                )
            f.write("</section>\n")
            f.write("</div>\n")

            f.writelines(HTML_end)


class Uncertainty:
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
            dikt["ISO_NAME"].append(methods.convert_iso_id_to_string(iso))
            dikt["REAC_NAME"].append(methods.reac_trad.get(str(reac), f"REAC_{reac}"))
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
        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc, squared=True
        )

        final_iso_reac_list, normalized_input_iso_reac_list = (
            cph.normalize_filter_iso_reac_list(
                reference_iso_reac_list=self.iso_reac_list,
                iso_reac_list=iso_reac_list,
                iso_list=iso_list,
                require_target=True,
            )
        )

        traces_colors, dashed_traces = cph.align_trace_styles(
            final_iso_reac_list=final_iso_reac_list,
            requested_iso_reac_list=normalized_input_iso_reac_list,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
        )

        vector = cph.build_vector_from_decomp(
            decomp_vec=self.decomp_vec,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )

        fig = plots.plot_profiles_per_iso_reac(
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

        return cph.export_static_plotly_figure(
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

        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc, squared=True
        )

        if nb_top_iso_reac is not None and (
            not isinstance(nb_top_iso_reac, int) or nb_top_iso_reac <= 0
        ):
            raise errors.UserInputError(
                "nb_top_iso_reac must be a strictly positive integer or None"
            )

        final_iso_reac_list, _ = cph.normalize_filter_iso_reac_list(
            reference_iso_reac_list=self.iso_reac_list,
            iso_reac_list=iso_reac_list,
            iso_list=iso_list,
            reac_list=reac_list,
            default_to_all=True,
        )
        if iso_reac_list in [None, []] and iso_list in [None, []]:
            final_iso_reac_list = cph.select_top_iso_reac_pairs(
                decomposition=self.decomposition,
                candidate_iso_reac_list=final_iso_reac_list,
                contrib_col="CONTRIBUTION INTEGRAL TO RELATIVE UNC SQUARED (COVAR WITH OTHER ISO-REAC INCLUDED)",
                nb_top_iso_reac=nb_top_iso_reac,
            )

        vector = cph.build_vector_from_decomp(
            decomp_vec=self.decomp_vec,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )

        fig = plots.plot_integrals_per_iso_reac(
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

        return cph.export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )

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
        output_html_path = cph.validate_html_output_path(output_html_path)
        if output_html_path is None:
            return None

        if not isinstance(isotopes_to_detail, list):
            isotopes_to_detail = [isotopes_to_detail]

        logo_path = os.path.join(
            os.path.dirname(__file__), "html_outputfile", "Logo.PNG"
        )
        text_intro = ""
        text_intro += f'<div style="display:flex; align-items:center; justify-content:center; gap:20px;"><img src="{logo_path}" width="110" height="110"></div>'
        text_intro += f"<h3><center>{pkg_fullname}</center></h3>"
        text_intro += f"<h2><center><u>Sandwich formula results</u></center></h2>"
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

        table_res = plots.create_html_table(headers=[], lines=[headers, results])

        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        case_vec_per_unit_lethargy = cph.build_lethargy_vector(
            reference_iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
            getter=self.appl_case.get_normalized_lethargy_sensitivity,
            fallback_to_zeros=True,
        )

        (
            trace_case_sensi_integrals,
            trace_case_sensi_profiles,
            trace_case_sensi_profiles_lethargy,
        ) = cph.build_interactive_sensitivity_figures(
            vector=self.__sensi_vec,
            lethargy_vector=case_vec_per_unit_lethargy,
            iso_reac_list=self.iso_reac_list,
            group_nb=self.group_nb,
            e_bins=self.e_bins,
            factor=val_factor,
            unit_str=unit_str,
            title_prefix="Application case",
        )

        dec_trace_integ, dec_trace = cph.build_interactive_integral_profile_figures(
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
            cph.build_interactive_covariance_figures(
                cov_mat=self.__cov_mat,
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
        case_iso_str = [methods.convert_iso_id_to_string(iso) for iso in case_iso]
        case_reac_str = [
            methods.reac_trad.get(str(reac), f"REAC_{reac}") for reac in case_reac
        ]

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
        plots.apply_interactive_report_layout(
            table_iso_reac,
            height=None,
            paper_bgcolor="rgba(255, 255, 255, 0.3)",
            margin=dict(l=20, r=20, t=20, b=20),
        )

        with open(output_html_path, "a", encoding="utf-8") as f:
            offline_control()
            f.writelines(HTML_intro)
            f.write(text_intro)
            f.write(table_res)
            f.write(
                plots.create_html_tabs(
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
                f'<section style="background:linear-gradient(#a8b0af, white)">\n'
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
                f'<section style="background:linear-gradient(#d2ebbb, white)">\n'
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
                f'<section style="background:linear-gradient(#bcc1d4, white)">\n'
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
                    isotope_id = methods.convert_iso_string_to_id(isotope)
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
                    trace_cov_submat, color_scale = plots.plot_submatrix(
                        cov_mat=self.__cov_mat,
                        iso_reac_list=self.iso_reac_list,
                        iso_reac_pair_to_plot=(iso_reac_1, iso_reac_2),
                        group_nb=self.group_nb,
                        title="Prior var-covar submatrix",
                    )

                    if trace_cov_submat != None:
                        plots.apply_interactive_report_layout(trace_cov_submat)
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
                f'<section style="background:linear-gradient(#809684, white)">\n'
                + "<br>\n"
            )
            f.write(
                f'<h2 style="text-align: center;">Isotopes and reactions in application case :</h2>'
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


class Bias:
    """
    Class to calculate the bias of a response based on the sensitivity vector and delta m (global nuclear data variation due to assimilation).
    The relative change in ND and sensitivity vectors are previously constructed and aligned when calling the function calcul_bias() (inside the class Assimilation).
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
                dikt["ISO_NAME"].append(methods.convert_iso_id_to_string(iso))
                dikt["REAC_NAME"].append(
                    methods.reac_trad.get(str(reac), f"REAC_{reac}")
                )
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

        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        final_iso_reac_list, normalized_input_iso_reac_list = (
            cph.normalize_filter_iso_reac_list(
                reference_iso_reac_list=self.iso_reac_list,
                iso_reac_list=iso_reac_list,
                iso_list=iso_list,
                require_target=True,
            )
        )

        traces_colors, dashed_traces = cph.align_trace_styles(
            final_iso_reac_list=final_iso_reac_list,
            requested_iso_reac_list=normalized_input_iso_reac_list,
            traces_colors=traces_colors,
            dashed_traces=dashed_traces,
        )

        vector = cph.build_vector_from_decomp(
            decomp_vec=self.decomp_vec,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )

        fig = plots.plot_profiles_per_iso_reac(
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

        return cph.export_static_plotly_figure(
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

        output_path = cph.validate_image_output_path(
            output_path=output_path, format=format
        )
        val_factor, unit_str = cph.resolve_plotting_unit(
            plotting_unit=plotting_unit, resp_calc=self.resp_calc
        )

        if nb_top_iso_reac is not None and (
            not isinstance(nb_top_iso_reac, int) or nb_top_iso_reac <= 0
        ):
            raise errors.UserInputError(
                "nb_top_iso_reac must be a strictly positive integer or None"
            )

        final_iso_reac_list, _ = cph.normalize_filter_iso_reac_list(
            reference_iso_reac_list=self.iso_reac_list,
            iso_reac_list=iso_reac_list,
            iso_list=iso_list,
            reac_list=reac_list,
            default_to_all=True,
        )
        if iso_reac_list in [None, []] and iso_list in [None, []]:
            final_iso_reac_list = cph.select_top_iso_reac_pairs(
                decomposition=self.decomposition,
                candidate_iso_reac_list=final_iso_reac_list,
                contrib_col="CONTRIBUTION INTEGRAL TO RELATIVE BIAS",
                nb_top_iso_reac=nb_top_iso_reac,
            )

        vector = cph.build_vector_from_decomp(
            decomp_vec=self.decomp_vec,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )

        fig = plots.plot_integrals_per_iso_reac(
            vector=vector,
            iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
            factor=val_factor,
            title=title if title else "Integral Bias Profiles",
            xaxis_title=xaxis_title,
            yaxis_title=yaxis_title if yaxis_title else f"Bias ({unit_str})",
        )

        return cph.export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )
