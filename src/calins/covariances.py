"""Nuclear data covariances container."""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import issparse

from ._logging import log_exec, write_and_print
from .constants import reac_trad
from .core.nuclides import convert_iso_id_to_string, normalize_iso_reac
from .exceptions import DimError, MissingDataError, UserInputError
from .io.covariances import detect_format, read_covariances
from .io.covariances.xlsx import write_covariances_xlsx
from .plotting.figures import plot_specific_covariance_matrix

__all__ = [
    "NDCovariances",
    "PosteriorNDCovariances",
]


def _iso_reac_pairs(cov_dataf):
    """(isotope, reaction) pairs present in a covariance DataFrame (isotope 0 excluded), sorted."""
    pairs = set(zip(cov_dataf["ISO_H"].tolist(), cov_dataf["REAC_H"].tolist()))
    pairs |= set(zip(cov_dataf["ISO_V"].tolist(), cov_dataf["REAC_V"].tolist()))
    return sorted((iso, reac) for iso, reac in pairs if iso != 0)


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
        List of (isotope_ID, reaction_ID) pairs present in the covariance data, sorted by isotope ID then reaction ID.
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
            self.format = detect_format(input_path)
            write_and_print(
                f"Format of ND covariances file {input_path} detected as {self.format}."
            )
        self._cov_dataf, self._e_bins, self.group_nb, self.header = read_covariances(
            input_path, self.format
        )
        self.iso_reac_list = _iso_reac_pairs(self._cov_dataf)

    @property
    def cov_dataf(self):
        return self._cov_dataf

    @cov_dataf.setter
    def cov_dataf(self, new_cov_dataf):
        # DataFrames built by CALINS < 1.0 stored the energy bins in a pseudo-row (0, 0, 0, 0)
        e_bins_row = (
            (new_cov_dataf["ISO_H"] == 0)
            & (new_cov_dataf["REAC_H"] == 0)
            & (new_cov_dataf["ISO_V"] == 0)
            & (new_cov_dataf["REAC_V"] == 0)
        )
        if e_bins_row.any():
            column = "COV" if "COV" in new_cov_dataf.columns else "STD"
            self.e_bins = list(new_cov_dataf.loc[e_bins_row, column].iloc[0])
            new_cov_dataf = new_cov_dataf[~e_bins_row].reset_index(drop=True)

        self._cov_dataf = new_cov_dataf
        self.iso_reac_list = _iso_reac_pairs(new_cov_dataf)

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

    def write_xlsx(self, output_path: str):
        """
        Writes the covariance data to an Excel file.

        The covariance blocks are written in the sheet ``COV`` and the energy bins in the sheet
        ``E_BINS``. The file can be re-imported later with NDCovariances(path, format='xlsx').
        String representations of lists will be automatically converted back to lists.

        Parameters
        -----------
        output_path : str
            [Required] Path to save the output Excel file.
        """
        if not output_path.endswith(".xlsx"):
            if os.path.isdir(output_path):
                output_path = os.path.join(
                    output_path,
                    os.path.basename(self.input_path or "nd_covariances") + ".xlsx",
                )
            else:
                output_path = output_path + ".xlsx"
        write_covariances_xlsx(output_path, self.cov_dataf, self.e_bins)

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
                    e_bin = f"{e_bin:.7E}"
                    output_file.write(f"{e_bin: >15}")
                output_file.write("\n")
            else:
                output_file.write(
                    f"The number of groups is {self.group_nb}. Covariance data file doesn't have its energy binning embeded.\n"
                )

            for row in self.cov_dataf.itertuples(index=False):
                if row.ISO_H == 0 or row.ISO_V == 0:
                    continue

                output_file.write(
                    f"{row.ISO_H: >12}{row.REAC_H: >12}{row.ISO_V: >12}{row.REAC_V: >12}{'1': >12}\n"
                )

                for cov_x in row.COV:
                    for i, cov in enumerate(cov_x):
                        if i > 0 and i % 5 == 0:
                            output_file.write("\n")
                        cov = f"{cov:.7E}"
                        output_file.write(f"{cov: >15}")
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
            return np.array(selected_rows["COV"].values[0])

        selected_rows = cov_dataf[
            (cov_dataf["ISO_H"] == iso_v)
            & (cov_dataf["REAC_H"] == reac_v)
            & (cov_dataf["ISO_V"] == iso_h)
            & (cov_dataf["REAC_V"] == reac_h)
        ]
        if len(selected_rows) > 0:
            return np.array(selected_rows["COV"].values[0]).T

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
            raise UserInputError("Format must be either 'png', 'jpg', 'jpeg' or 'pdf'")
        if not output_path.endswith(f".{format}"):
            output_path = output_path + f".{format}"
        with open(output_path, "w"):
            pass

        iso_reac_horizontal = normalize_iso_reac(iso_reac_horizontal)
        iso_reac_vertical = normalize_iso_reac(iso_reac_vertical)

        covariance_block = self.get_covariance_block(
            iso_reac_horizontal, iso_reac_vertical
        )
        if covariance_block is None:
            raise MissingDataError(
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
                raise MissingDataError(
                    "Couldn't find the auto-covariance blocks required to build the cross-covariance margins."
                )

            horizontal_label = f"{convert_iso_id_to_string(iso_reac_horizontal[0])} ({reac_trad.get(str(iso_reac_horizontal[1]), f'REAC_{iso_reac_horizontal[1]}').lower()})"
            vertical_label = f"{convert_iso_id_to_string(iso_reac_vertical[0])} ({reac_trad.get(str(iso_reac_vertical[1]), f'REAC_{iso_reac_vertical[1]}').lower()})"

        if title == None:
            title = (
                f"Covariances {convert_iso_id_to_string(iso_reac_horizontal[0])} {reac_trad.get(str(iso_reac_horizontal[1]), f'REAC_{iso_reac_horizontal[1]}').lower()} [{self.group_nb}g]"
                if same_pair
                else f"Cross-covariances {convert_iso_id_to_string(iso_reac_horizontal[0])} [{self.group_nb}g]"
            )

        fig = plot_specific_covariance_matrix(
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


class PosteriorNDCovariances(NDCovariances):
    """
    Posterior (adjusted) nuclear data covariances resulting from a GLLSM assimilation.

    Usually obtained with ``Assimilation.post_cov_data``. It is an ``NDCovariances`` object
    (``cov_dataf``, ``iso_reac_list``, ``write_xlsx``, ``write_txt``, ``plot_specific``, ...): it can
    be given to ``calcul_uncertainty`` or ``calcul_Ck`` (with all their filtering options), and to
    ``calcul_bias`` since it also carries the relative adjustment of the nuclear data ``delta_mu``.

    The posterior covariances only cover the (isotope, reaction) pairs of the assimilation: the
    other pairs of a case are ignored (warning), as for any covariance file.

    Additional attributes
    ----------------------
    cov_mat : np.ndarray
        Full posterior covariance matrix, aligned on ``assimilation_iso_reac_list``.
    delta_mu : np.ndarray or None
        Relative adjustment of the nuclear data (ND_post - ND_prior) / ND_prior, aligned on
        ``assimilation_iso_reac_list``.
    assimilation_iso_reac_list : list of tuples
        (isotope ID, reaction ID) pairs of the assimilation, in the order of ``cov_mat`` and ``delta_mu``.
    prior_cov_data : NDCovariances or None
        Prior covariances used for the assimilation.

    ``input_path`` is ``None`` and ``format`` is ``"posterior"``. The blocks of ``cov_dataf`` are
    views on ``cov_mat`` (``ISO_H``/``REAC_H`` >= ``ISO_V``/``REAC_V`` in the list order, null blocks
    are not stored).
    """

    def __init__(
        self,
        cov_mat,
        iso_reac_list: list,
        group_nb: int,
        delta_mu=None,
        e_bins=None,
        prior_cov_data=None,
        header: str = None,
    ):
        """
        Initializes the PosteriorNDCovariances object.

        Parameters
        -----------
        cov_mat : np.ndarray or scipy.sparse matrix
            [Required] Posterior covariance matrix, aligned on ``iso_reac_list``.
        iso_reac_list : list of tuples (int ISO, int REAC)
            [Required] (isotope, reaction) pairs giving the order of the blocks of ``cov_mat``.
        group_nb : int
            [Required] Number of energy groups.
        delta_mu : array-like, optional
            Relative adjustment of the nuclear data, aligned on ``iso_reac_list`` (required by ``calcul_bias``).
        e_bins : list, optional
            Energy bins boundaries.
        prior_cov_data : NDCovariances, optional
            Prior covariances used for the assimilation.
        header : str, optional
            Header used by ``write_txt`` (two lines, the number of groups starting the second one).
        """
        cov_mat = (
            cov_mat.toarray() if issparse(cov_mat) else np.asarray(cov_mat, dtype=float)
        )
        iso_reac_list = [(int(iso), int(reac)) for iso, reac in iso_reac_list]
        group_nb = int(group_nb)
        size = len(iso_reac_list) * group_nb
        if cov_mat.shape != (size, size):
            raise DimError(
                f"The posterior covariance matrix {cov_mat.shape} is not consistent with the iso-reac list ({len(iso_reac_list)} pairs) and the number of groups ({group_nb})."
            )
        if delta_mu is not None:
            delta_mu = np.asarray(delta_mu, dtype=float).ravel()
            if len(delta_mu) != size:
                raise DimError(
                    f"The adjustment vector delta_mu ({len(delta_mu)}) is not consistent with the iso-reac list ({len(iso_reac_list)} pairs) and the number of groups ({group_nb})."
                )

        self.input_path = None
        self.format = "posterior"
        self.group_nb = group_nb
        self.header = (
            header
            if header is not None
            else f"CALINS posterior covariances (GLLSM assimilation)\n{group_nb: >12}\n"
        )
        self._e_bins = list(e_bins) if e_bins is not None else []
        self.cov_mat = cov_mat
        self.delta_mu = delta_mu
        self.assimilation_iso_reac_list = iso_reac_list
        self.prior_cov_data = prior_cov_data

        rows = []
        for i, (iso_v, reac_v) in enumerate(iso_reac_list):
            for j in range(i, len(iso_reac_list)):
                block = cov_mat[
                    i * group_nb : (i + 1) * group_nb, j * group_nb : (j + 1) * group_nb
                ]
                if not block.any():
                    continue
                iso_h, reac_h = iso_reac_list[j]
                rows.append((iso_h, reac_h, iso_v, reac_v, block))
        self.cov_dataf = pd.DataFrame(
            rows, columns=["ISO_H", "REAC_H", "ISO_V", "REAC_V", "COV"]
        )
