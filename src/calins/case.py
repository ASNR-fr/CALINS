"""Sensitivity case (one SDF file)."""

import os

import numpy as np

from ._logging import log_exec, warn
from .constants import reac_trad
from .core.nuclides import convert_iso_id_to_string, convert_iso_string_to_id
from .exceptions import DimError, MissingDataError, UserInputError
from .io.sdf import (
    _read_energy_bins,
    _read_group_nb,
    _read_resp_calc,
    _read_resp_expe,
    condense_binning,
    read_sdf,
)
from .plotting.figures import plot_integrals_per_iso_reac, plot_profiles_per_iso_reac
from .plotting.helpers import (
    align_trace_styles,
    export_static_plotly_figure,
    normalize_filter_iso_reac_list,
    resolve_plotting_unit,
    validate_image_output_path,
)
from .reporting.case_report import CaseReportMixin

__all__ = [
    "Case",
]


class Case(CaseReportMixin):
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

        self._sensi_index = None

        sdf_data = read_sdf(
            input_sdf_path=sdf_path,
            filter_min_ratio_sensi_abs=filter_min_ratio_sensi_abs,
            occurrences_rule=occurrences_rule,
            mcnp=mcnp,
            std=std,
        )
        self._sensitivities = sdf_data.sensitivities
        self.group_nb = sdf_data.group_nb

        if self.group_nb != len(self.sensitivities["SENSI"][0]):
            raise DimError(
                f"The energy group number in the header of the sdf files is not equal to the first iso-reac sensitivity vector length - Check your sdf file : {self.casename}"
            )

        self.e_bins = sdf_data.e_bins

        self._iso_reac_list = [
            (iso, reac)
            for (iso, reac) in zip(
                self.sensitivities["ISO"].to_list(),
                self.sensitivities["REAC"].to_list(),
            )
        ]
        self._iso_list = list(set(v[0] for v in self._iso_reac_list))
        self._reac_list = list(set(v[1] for v in self._iso_reac_list))

        if self.resp_calc is None or self.sigma_resp_calc is None:
            self._set_resp_calc(sdf_data.resp_calc, sdf_data.sigma_resp_calc)

        if self.resp_expe is None or self.sigma_resp_expe is None:
            self._set_resp_expe(sdf_data.resp_expe, sdf_data.sigma_resp_expe)

    @property
    def sensitivities(self):
        return self._sensitivities

    @sensitivities.setter
    def sensitivities(self, new_sensi_df):
        self._sensitivities = new_sensi_df
        self._sensi_index = None
        self.iso_reac_list = [
            (iso, reac)
            for (iso, reac) in zip(
                self.sensitivities["ISO"].to_list(),
                self.sensitivities["REAC"].to_list(),
            )
        ]

    def _row_position(self, isotope, reaction):
        """Row position of (isotope, reaction) in ``sensitivities`` (``None`` if absent).

        The index is rebuilt when the DataFrame is replaced, its length changes or
        the indexed row no longer matches (in-place modification).
        """
        df = self._sensitivities
        key = (isotope, reaction)
        if (
            self._sensi_index is not None
            and self._sensi_index[0] is df
            and self._sensi_index[1] == len(df)
        ):
            pos = self._sensi_index[2].get(key)
            if pos is None:
                return None
            if df["ISO"].iat[pos] == isotope and df["REAC"].iat[pos] == reaction:
                return pos
        positions = {}
        for pos, (iso, reac) in enumerate(zip(df["ISO"], df["REAC"])):
            positions.setdefault((int(iso), int(reac)), pos)
        self._sensi_index = (df, len(df), positions)
        return positions.get(key)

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

    def _read_lines(self):
        with open(self.sdf_path) as f:
            return f.readlines()

    def read_group_number(self):
        self.group_nb = _read_group_nb(self._read_lines(), self.sdf_path)

    def read_energy_bins(self):
        self.e_bins = _read_energy_bins(
            self._read_lines(), self.group_nb, self.sdf_path
        )

    def _set_resp_calc(self, resp_calc, sigma_resp_calc):
        if resp_calc is None:
            warn(
                f"No calculated response was extracted from the file {self.sdf_path}.",
                bypass_verbose=True,
            )
            return
        self.resp_calc, self.sigma_resp_calc = resp_calc, sigma_resp_calc

    def _set_resp_expe(self, resp_expe, sigma_resp_expe):
        if resp_expe is None:
            warn(
                f"No experimental response was extracted from the file {self.sdf_path}.",
                bypass_verbose=True,
            )
            return
        self.resp_expe, self.sigma_resp_expe = resp_expe, sigma_resp_expe

    def read_resp_calc(self):
        self._set_resp_calc(*_read_resp_calc(self._read_lines()))

    def read_resp_expe(self):
        self._set_resp_expe(*_read_resp_expe(self._read_lines()))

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

        fig = plot_profiles_per_iso_reac(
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

        if reac_list in [None, []]:
            reac_list = [int(x) for x in reac_trad.keys() if x != "1"]

        final_iso_reac_list, _ = normalize_filter_iso_reac_list(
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

        fig = plot_integrals_per_iso_reac(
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

        return export_static_plotly_figure(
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
                raise UserInputError(
                    f"The two energy binings are not compatibles for compression\n\
                    Output ebin {o_ebin} not in input ebins {energy_bins}"
                )

        pass_line = 0

        for i, row in self.sensitivities.iterrows():
            sensis = row["SENSI"]
            self.sensitivities.at[i, "SENSI"] = condense_binning(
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
        input_energy_bins = [f"{j:.6E}" for j in input_energy_bins]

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

            means = [f"{j:.6E}" for j in means]
            stds = [f"{j:.6E}" for j in stds]
            integral = f"{integral:.6E}"
            integral_std = f"{integral_std:.6E}"
            integral_abs = f"{integral_abs:.6E}"
            integral_oppose = f"{integral_oppose:.6E}"
            sigma_oppose = f"{sigma_oppose:.6E}"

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
        for iso_reac, profile in sensi_nuclide.items():
            iso_idx = iso_reac.split()[0]
            reac_idx = iso_reac.split()[1]
            iso_trad_str = convert_iso_id_to_string(iso_idx).lower()
            reac_trad_str = reac_trad.get(
                str(int(reac_idx)), f"REAC_{int(reac_idx)}"
            ).lower()

            text += (
                f"{iso_trad_str: <13}{reac_trad_str: <17}{iso_idx: >5}{reac_idx: >7}\n"
            )
            text += "      0      0\n"
            text += "  0.000000E+00  0.000000E+00      0      0\n"
            text += f"{profile['integral']: >14}{profile['integral_std']: >14}{profile['integral_abs']: >14}{profile['integral_oppose']: >14}{profile['sigma_oppose']: >14}\n"

            for idx, sensi in enumerate(profile["means"]):
                if idx > 0 and idx % 5 == 0:
                    text += "\n"
                text += f"{sensi: >14}"
            text += "\n"

            for idx, std in enumerate(profile["stds"]):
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
            isotope = convert_iso_string_to_id(isotope)
        elif not isinstance(isotope, int):
            raise UserInputError(
                f"isotope must be a str or an int and was provided as {type(isotope).__name__}"
            )

        if not isinstance(reaction, int):
            raise UserInputError(
                f"reaction must be an int, but was provided as {type(reaction).__name__}"
            )

        try:
            sensi_values = self.sensitivities["SENSI"].iat[
                self._row_position(isotope, reaction)
            ]
        except:
            raise MissingDataError(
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
            isotope = convert_iso_string_to_id(isotope)
        elif not isinstance(isotope, int):
            raise UserInputError(
                f"isotope must be a str or an int and was provided as {type(isotope).__name__}"
            )

        if not isinstance(reaction, int):
            raise UserInputError(
                f"reaction must be an int, but was provided as {type(reaction).__name__}"
            )

        try:
            column = "SENSI_INTEGRAL_ABS" if absolute_value else "SENSI_INTEGRAL"
            sensi_value = self.sensitivities[column].iat[
                self._row_position(isotope, reaction)
            ]
        except:
            raise MissingDataError(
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
            isotope = convert_iso_string_to_id(isotope)
        elif not isinstance(isotope, int):
            raise UserInputError(
                f"isotope must be a str or an int and was provided as {type(isotope).__name__}"
            )

        if not isinstance(reaction, int):
            raise UserInputError(
                f"reaction must be an int, but was provided as {type(reaction).__name__}"
            )

        sensi_values = self.get_sensitivity_values(isotope, reaction)
        lethargy_widths = np.diff(np.log(self.e_bins))

        if len(sensi_values) != len(lethargy_widths):
            raise DimError(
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
                raise UserInputError(
                    "Invalid energy_region. Must be 'thermal', 'epithermal', 'fast' or 'all'."
                )
        elif isinstance(energy_region, list) and len(energy_region) == 2:
            boundaries = energy_region
        else:
            raise UserInputError(
                "energy_region must be a str ('thermal', 'epithermal', 'fast' or 'all') or a list of two values [Emax, Emin]"
            )

        max_energy, min_energy = boundaries

        if min_energy >= max_energy:
            raise UserInputError("Emax should be greater than Emin")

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
