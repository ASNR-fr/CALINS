"""GLLSM data assimilation."""

import copy
import os
from math import sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from .._logging import log_exec, warn, write_and_print
from ..analysis.bias import Bias
from ..analysis.uncertainty import Uncertainty
from ..case import Case
from ..core.alignment import check_correspondences, make_sensi_vectors_and_cov_matrix
from ..core.linalg import spd_factor, spd_solve
from ..covariances import NDCovariances, PosteriorNDCovariances
from ..exceptions import DimError, MissingDataError, SensInputError, UserInputError
from ..plotting.figures import plot_integrals_per_iso_reac, plot_profiles_per_iso_reac
from ..plotting.helpers import (
    align_trace_styles,
    build_vector_from_decomp,
    export_static_plotly_figure,
    normalize_filter_iso_reac_list,
    select_top_iso_reac_pairs_by_vector,
    validate_image_output_path,
)
from ..reporting.assimilation_report import AssimilationReportMixin
from .usl import USLMixin

__all__ = [
    "Assimilation",
]


class Assimilation(USLMixin, AssimilationReportMixin):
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
        List of isotope-reaction pairs (iso_ID, reac_ID) to consider for assimilation, sorted by isotope ID then reaction ID.
        The vectors and matrices below follow this order.
    cov_mat : scipy.sparse.csr_matrix
        Prior covariance matrix, aligned on iso_reac_list.
    cov_mat_post : matrix
        Posterior covariance matrix, aligned on iso_reac_list (after GLLSM).
    delta_mu : np.ndarray
        Relative adjustment of the nuclear data (ND_post - ND_prior) / ND_prior, aligned on iso_reac_list (after GLLSM).
    post_cov_data : PosteriorNDCovariances
        Posterior covariances (and delta_mu) as an NDCovariances object, built at the first access (after GLLSM).
        Can be given to calcul_uncertainty, calcul_Ck and calcul_bias, or exported with write_xlsx / write_txt.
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
    USL_gllsm : USLResult (dict)
        GLLSM Upper Subcritical Limit results. Keys: ``'USL'``, ``'calculational_margin'``, ``'bias'``, ``'std'``, ``'K'``, ``'N'``, ``'coverage'``, ``'confidence'``.
    USL_parametric : USLResult (dict)
        Parametric USL results (assumes normal C/E distribution). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta'``, ``'sigma_beta'``, ``'kappa'``, ``'k_bar'``,
        ``'Delta_m'``, ``'s_k'``, ``'sigma_bar_k'``, ``'N'``, ``'coverage'``, ``'confidence'``, ``'shapiro_stat'``, ``'shapiro_pvalue'``, ``'normality_passed'``.
    USL_nonparametric : USLResult (dict)
        Nonparametric rank-order USL results (distribution-free). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta'``, ``'sigma_beta'``, ``'min_k_tilde'``,
        ``'Delta_m'``, ``'sigma_beta'``, ``'CNP'``, ``'m_NP'``, ``'N'``, ``'coverage'``.
        ``'USL'`` and ``'calculational_margin'`` are ``None`` when CNP ≤ 0.4 (insufficient benchmarks).
    USL_whisper : USLResult (dict)
        Whisper extreme-value USL results (Ck-weighted). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta_ev'``, ``'sigma_beta'``, ``'Delta_m'``,
        ``'m'``, ``'m_tilde'``, ``'m0'``, ``'N'``, ``'confidence'``, ``'ck_max'``, ``'ck_acc'``, ``'w_req'``, ``'w_sum'``, ``'noncoverage_penalty'``.
    USL_trending : USLResult (dict)
        Linear trending USL results (single-sided lower tolerance band). Keys: ``'USL'``, ``'calculational_margin'``, ``'beta_0'``, ``'beta_1'``,
        ``'beta_x'``, ``'sigma_beta_x'``, ``'S_p'``, ``'sigma_fit'``, ``'sigma_bar'``, ``'S_xx'``, ``'x_bar'``, ``'k_bar'``, ``'x_eval'``,
        ``'Delta_m'``, ``'N'``, ``'confidence'``, ``'coverage'``, ``'t_fit'``, ``'t_critical'``, ``'trend_significant'``.
        ``'USL'`` and ``'calculational_margin'`` are ``None`` when N < 3 (insufficient benchmarks).
    has_run : bool
        True once :meth:`run` has been executed.
    [+ explicit internal attributes...]

    Methods
    --------
    run():
        Computes the assimilation and the validation methods (called at construction unless ``auto_run=False``).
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
        validation_methods: bool = True,
        auto_run: bool = True,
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
            Values must be between -1 and 1 (inclusive). Diagonal is ignored (overwritten to 1).
        MOS : float, optional
            Margin of Subcriticality (default 0.05). Used in USL calculations: USL = 1 - CM - MOS.
        gllsm : bool, optional
            Flag to indicate whether to compute the GLLS method.
        validation_methods : bool, optional
            Flag to indicate whether to perform validation methods.
        auto_run : bool, optional
            If True (default), the assimilation and the validation methods are computed (and the
            HTML report exported) at construction. If False, only the data are prepared: call
            :meth:`run` to compute.
        """

        self.bench_cases = benchmarks_list[:]

        # Store the original covariance data object
        self.cov_data = cov_data

        if not validation_methods and not gllsm:
            raise UserInputError("Either validation_methods or gllsm must be True.")

        for i, bench_data in enumerate(self.bench_cases):
            if isinstance(bench_data, (Path, str)):

                self.bench_cases[i] = Case(sdf_path=bench_data)

            elif isinstance(bench_data, Case):
                pass

            else:
                raise SensInputError(
                    f"Wrong sensitivity type for {i+1}th case of the benchmarks list : {bench_data} - Choose case object, Path, or string"
                )

            if (
                self.bench_cases[i].resp_expe == None
                or self.bench_cases[i].sigma_resp_expe == None
            ):
                raise SensInputError(
                    f"The case {self.bench_cases[i].casename} is used as a experimental benchmark case but doesn't have an experimental response value/sigma - Check you sdf file or your case construction (arguments)"
                )

        if isinstance(appl_case, (Path, str)):
            appl_case = Case(sdf_path=appl_case)

        elif isinstance(appl_case, Case):
            appl_case = appl_case
        elif appl_case is None:
            pass
        else:
            raise SensInputError(
                "Wrong sensitivity type for application case data - Choose case, Path, or string"
            )

        if iso_reac_list != None:
            for i, pair in enumerate(iso_reac_list):
                if not isinstance(pair, tuple):
                    raise UserInputError(
                        f"The isotope-reaction pair '{pair}' should be a tuple."
                    )

        self.output_html_path = output_html_path

        self.Ck_threshold = Ck_threshold
        if Ck_threshold != None and appl_case == None:
            raise UserInputError(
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
                raise DimError(
                    f"expe_correlations must be a ({n_bench}, {n_bench}) matrix matching the number of benchmarks, got {expe_correlations.shape}"
                )
            # Symmetry check
            if not np.allclose(expe_correlations, expe_correlations.T):
                raise UserInputError("expe_correlations must be a symmetric matrix")
            # Values in [0, 1] check (off-diagonal)
            off_diag_mask = ~np.eye(n_bench, dtype=bool)
            if np.any(expe_correlations[off_diag_mask] < -1) or np.any(
                expe_correlations[off_diag_mask] > 1
            ):
                raise UserInputError(
                    "expe_correlations off-diagonal values must be between -1 and 1"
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
            [None for i in range(len(self.bench_cases))],
            [False for i in range(len(self.bench_cases))],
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

        check_correspondences(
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
        self.plotting_unit = plotting_unit
        self.isotopes_to_detail = isotopes_to_detail
        if self.appl_case == None and self.validation_methods:
            # Whisper and trending methods are built on the application/benchmark Ck
            warn(
                "No application case: the Whisper and trending validation methods (based on the application/benchmarks similarity Ck) are disabled."
            )

        # Results, filled by run()
        self.prior_uncertainty = None
        self.post_uncertainty = None
        self.bias = None
        self.bias_std = None
        self.prior_chi2 = None
        self.post_chi2 = None
        self.USL_gllsm = None
        self.USL_parametric = None
        self.USL_nonparametric = None
        self.USL_whisper = None
        self.USL_trending = None
        self.has_run = False

        if auto_run:
            self.run()

    def run(self):
        """Compute the GLLSM assimilation and/or the validation methods, then export the HTML
        report (if ``output_html_path`` is set).

        Called at construction unless ``auto_run=False``. The computation is done once: the
        next calls return the object unchanged.

        Returns
        -------
        Assimilation
            The object itself.
        """
        if self.has_run:
            return self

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
        self.has_run = True

        self.export_to_html(
            output_html_path=self.output_html_path,
            plotting_unit=self.plotting_unit,
            isotopes_to_detail=self.isotopes_to_detail,
        )
        return self

    @property
    def post_cov_data(self):
        """Posterior covariances of the assimilation as a PosteriorNDCovariances object.

        Built at the first access from ``cov_mat_post`` and ``delta_mu`` (aligned on
        ``iso_reac_list``). It can be given to ``calcul_uncertainty``, ``calcul_Ck`` and
        ``calcul_bias`` like any NDCovariances object.
        """
        if getattr(self, "cov_mat_post", None) is None:
            raise MissingDataError(
                "The posterior covariances are only available once the GLLSM assimilation has been computed (gllsm=True, run())."
            )
        if getattr(self, "_post_cov_data", None) is None:
            self._post_cov_data = PosteriorNDCovariances(
                cov_mat=self.cov_mat_post,
                iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                delta_mu=self.delta_mu,
                e_bins=self.cov_data.e_bins,
                prior_cov_data=self.cov_data,
            )
        return self._post_cov_data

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
            sensi_vecs, cov_mat, iso_reac_list = make_sensi_vectors_and_cov_matrix(
                cases_list=[*self.bench_cases, self.appl_case],
                cov_data=self.cov_data,
                operation="union",
                iso_reac_list=iso_reac_list,
                reac_list=reac_list,
                iso_list=iso_list,
                exclude_iso=exclude_iso,
                exclude_reac=exclude_reac,
            )
            benchmark_vecs = sensi_vecs[: len(self.bench_cases)]
            case_vec = sensi_vecs[-1]
        else:
            sensi_vecs, cov_mat, iso_reac_list = make_sensi_vectors_and_cov_matrix(
                cases_list=[*self.bench_cases],
                cov_data=self.cov_data,
                operation="union",
                iso_reac_list=iso_reac_list,
                reac_list=reac_list,
                iso_list=iso_list,
                exclude_iso=exclude_iso,
                exclude_reac=exclude_reac,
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

            raise DimError(
                "The vertical dimension of the benchmarks matrix is not equal to the length of the benchmark list"
            )

        if self.appl_case != None:
            if (
                not np.shape(self.cov_mat)[0]
                == np.shape(self.cov_mat)[1]
                == len(self.case_vec)
                == np.shape(self.bench_sensi_mat)[1]
            ):

                raise DimError(
                    f"The sensitivities and uncertainties data doesn't have the same dimensions - Check your energy groups number - (or internal iso-reac variable error)\n\
                    DIMENSIONS : Cov Mat {np.shape(self.cov_mat)[0]} (should be square matrix) | Application Case Vec {len(self.case_vec)} | Bench Mat (vertical axe) {np.shape(self.bench_sensi_mat)[1]}"
                )

            if self.appl_case.group_nb != int(
                np.shape(self.cov_mat)[0] / len(self.iso_reac_list)
            ):
                raise DimError(
                    f"The energy group number of your application case is not equal to the covariance matrix group number - Check your sdf file {self.appl_case.casename}, and you covariance file"
                )
        else:
            if (
                not np.shape(self.cov_mat)[0]
                == np.shape(self.cov_mat)[1]
                == np.shape(self.bench_sensi_mat)[1]
            ):

                raise DimError(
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
        def filter_chi2(W0SexpT, C_SexpW0SexpT_factor):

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

                        individual_chi2.append(
                            self.prior_chi2 * len(self.bench_cases)
                            - delta_CE_i
                            @ spd_solve(spd_factor(C_SexpW0SexpT_i), delta_CE_i)
                        )

                elif self.filtering_chi2_method == "diagonal":
                    # delta_CE_vec is relative (C-E)/C, consistently with C_SexpW0SexpT^-1
                    C_SexpW0SexpT_inv_diag = np.diag(
                        spd_solve(C_SexpW0SexpT_factor, np.eye(len(self.bench_cases)))
                    )
                    for i in range(len(self.bench_cases)):

                        individual_chi2.append(
                            self.delta_CE_vec[i] ** 2 * C_SexpW0SexpT_inv_diag[i]
                        )

                self.bench_list["INDIVIDUAL CHI2"] = individual_chi2

                # --- Those arrays are changing over time, everytime a bench case is removed
                C_SexpW0SexpT_factor_i = None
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
                        raise UserInputError(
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

                    C_SexpW0SexpT_factor_i = spd_factor(C_SexpW0SexpT_i)

                    chi2 = delta_CE_i @ spd_solve(C_SexpW0SexpT_factor_i, delta_CE_i)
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

                self.B_mat = spd_solve(C_SexpW0SexpT_factor_i, W0SexpT_i.T).T

                self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

                self.cov_mat_delta = csr_matrix(
                    self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
                )

            else:
                self.B_mat = spd_solve(C_SexpW0SexpT_factor, W0SexpT.T).T

                self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

                self.cov_mat_delta = csr_matrix(
                    self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
                )

        # Function to filter out experiments with low Ck similarity coefficients
        def filter_Ck():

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
                raise UserInputError(
                    "Your Ck filtering threshold is leading to the removal of every benchmark case of your list. Please, choose other benchmark cases, or increasing your threshold."
                )
            self.bench_sensi_mat = Sexp_i
            self.expe_mat = C_i
            self.delta_CE_vec = delta_CE_i

            W0SexpT = self.cov_mat @ self.bench_sensi_mat.T

            SexpW0SexpT = self.bench_sensi_mat @ W0SexpT

            C_SexpW0SexpT = np.add(self.expe_mat, SexpW0SexpT)

            self.B_mat = spd_solve(spd_factor(C_SexpW0SexpT), W0SexpT.T).T

            self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

            self.cov_mat_delta = csr_matrix(
                self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
            )

        # Beginning of the assimilation process
        W0SexpT = self._W0SexpT
        SexpW0SexpT = self._SexpW0SexpT

        C_SexpW0SexpT = np.add(self.expe_mat, SexpW0SexpT)

        # Cholesky factorisation (the explicit inverse is never formed)
        C_SexpW0SexpT_factor = spd_factor(C_SexpW0SexpT)

        # Compute a priori global Chi2
        chi2 = self.delta_CE_vec @ spd_solve(C_SexpW0SexpT_factor, self.delta_CE_vec)
        chi2 = chi2 / len(self.bench_cases)
        self.prior_chi2 = chi2

        write_and_print(f"{2*'    '}Assimilation - initial Chi2:")
        write_and_print(f"{2*'    '}    -> {self.prior_chi2}")

        # Filtering on chi2 and Ck if needed
        # Filter on chi2 before filter on Ck because Ck changes W0SexpT and C_SexpW0SexpT
        if self.targetted_chi2 != None:
            filter_chi2(W0SexpT=W0SexpT, C_SexpW0SexpT_factor=C_SexpW0SexpT_factor)

        if self.Ck_threshold != None:
            filter_Ck()

        if self.Ck_threshold == None and self.targetted_chi2 == None:

            self.B_mat = spd_solve(C_SexpW0SexpT_factor, W0SexpT.T).T

            self.delta_mu = -1 * self.B_mat @ self.delta_CE_vec

            self.cov_mat_delta = csr_matrix(
                self.B_mat @ (self.bench_sensi_mat @ self.cov_mat)
            )

        self.appl_to_bench_weights = (
            self.case_vec @ self.B_mat if self.appl_case != None else None
        )

        self.cov_mat_post = np.subtract(self.cov_mat, self.cov_mat_delta)

    def calcul_SexpW1SexpT(self):
        self._SexpW1SexpT = self.bench_sensi_mat @ (
            self.cov_mat_post @ self.bench_sensi_mat.T
        )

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
            b
            for b in range(len(self.bench_list))
            if self.bench_list["REMOVED"][b] == False
        ]
        len_bench_cases = len(present)
        resp_calc_post = np.asarray(self._resp_calc_post, dtype=float)
        resp_expe = np.array(
            [self.bench_cases[b].resp_expe for b in present], dtype=float
        )
        rel_sigma_expe = (
            np.array(
                [self.bench_cases[b].sigma_resp_expe for b in present], dtype=float
            )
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

        chi2 = delta_CE_vec_post @ spd_solve(
            spd_factor(C_SexpW1SexpT), delta_CE_vec_post
        )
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
        output_path = validate_image_output_path(output_path=output_path, format=format)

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
            decomp_vec=self.delta_mu,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )
        fig = plot_profiles_per_iso_reac(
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

        return export_static_plotly_figure(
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
        output_path = validate_image_output_path(output_path=output_path, format=format)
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
            final_iso_reac_list = select_top_iso_reac_pairs_by_vector(
                vector=self.delta_mu,
                candidate_iso_reac_list=final_iso_reac_list,
                full_iso_reac_list=self.iso_reac_list,
                group_nb=self.group_nb,
                nb_top_iso_reac=nb_top_iso_reac,
            )
        vector = build_vector_from_decomp(
            decomp_vec=self.delta_mu,
            full_iso_reac_list=self.iso_reac_list,
            selected_iso_reac_list=final_iso_reac_list,
            group_nb=self.group_nb,
        )
        fig = plot_integrals_per_iso_reac(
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

        return export_static_plotly_figure(
            fig=fig,
            output_path=output_path,
            format=format,
            width=width,
            height=height,
            show=show,
        )
