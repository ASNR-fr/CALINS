"""CALINS - CALculations and Investigations on Nuclear data uncertainties and Sensitivities.

Public API::

    import calins as cl

    case = cl.Case("my_case.sdf")
    cov = cl.NDCovariances("my_covariances.coverx")
    unc = cl.calcul_uncertainty(case, cov)

Options are set through :data:`calins.config` (``verbose``, ``offline_export``, ``log_dir``).
"""

import importlib
import warnings

from .analysis.bias import Bias, calcul_bias
from .analysis.comparison import (
    compare_row,
    compare_sensitivities,
    is_values_in_agreement,
)
from .analysis.screening import (
    build_sensitive_dataframe,
    display_dataframe,
    display_most_sensitive_cases,
    filter_cases,
    filter_common_data,
    find_sensitive_cases,
    find_sensitive_cases_for_combination,
    plot_sensitivity_heatmap,
    sort_case_sensitivities,
)
from .analysis.similarity import calcul_Ck, calcul_E, calcul_G, calcul_G_CEA, calcul_SSR
from .analysis.uncertainty import Uncertainty, calcul_uncertainty
from .assimilation import Assimilation
from .case import Case
from .config import config
from .constants import iso_z, iso_z_inv, reac_trad, reac_trad_inv, register_reaction
from .core.alignment import (
    align_sensi_vectors,
    check_correspondences,
    check_dimmensions,
    get_common_iso_reac_list,
    make_cov_matrix,
    make_sensi_vectors,
    make_sensi_vectors_and_cov_matrix,
)
from .core.nuclides import (
    convert_iso_id_to_string,
    convert_iso_string_to_id,
    normalize_iso_reac,
)
from .covariances import NDCovariances, PosteriorNDCovariances
from .datatypes import CovarianceData, SensitivityData, SimilarityResult, USLResult
from .exceptions import (
    CalinsError,
    DimError,
    EmptyParsingError,
    MissingDataError,
    SensInputError,
    UserInputError,
)
from .io.covariances import (
    format_comac_to_dataframe,
    format_gendf_to_dataframe,
    format_scale_binary_to_dataframe,
    format_scale_corr_to_dataframe,
    format_scale_txt_to_dataframe,
    format_xlsx_to_dataframe,
    read_covariances,
)
from .io.sdf import condense_binning, condense_sdf, format_sensi_to_dataframe, read_sdf
from .version import __version__

__all__ = [
    "__version__",
    "config",
    # constants
    "reac_trad",
    "reac_trad_inv",
    "register_reaction",
    "iso_z",
    "iso_z_inv",
    # exceptions
    "CalinsError",
    "EmptyParsingError",
    "DimError",
    "SensInputError",
    "UserInputError",
    "MissingDataError",
    # data model
    "CovarianceData",
    "SensitivityData",
    "SimilarityResult",
    "USLResult",
    # classes
    "Case",
    "NDCovariances",
    "PosteriorNDCovariances",
    "Assimilation",
    "Uncertainty",
    "Bias",
    # file formats
    "read_sdf",
    "format_sensi_to_dataframe",
    "condense_binning",
    "condense_sdf",
    "read_covariances",
    "format_comac_to_dataframe",
    "format_gendf_to_dataframe",
    "format_scale_corr_to_dataframe",
    "format_scale_binary_to_dataframe",
    "format_scale_txt_to_dataframe",
    "format_xlsx_to_dataframe",
    # nuclides and alignment
    "convert_iso_id_to_string",
    "convert_iso_string_to_id",
    "normalize_iso_reac",
    "make_cov_matrix",
    "get_common_iso_reac_list",
    "make_sensi_vectors",
    "align_sensi_vectors",
    "make_sensi_vectors_and_cov_matrix",
    "check_dimmensions",
    "check_correspondences",
    # analyses
    "calcul_E",
    "calcul_SSR",
    "calcul_G_CEA",
    "calcul_G",
    "calcul_Ck",
    "calcul_uncertainty",
    "calcul_bias",
    "compare_sensitivities",
    "compare_row",
    "is_values_in_agreement",
    "filter_cases",
    "filter_common_data",
    "find_sensitive_cases_for_combination",
    "find_sensitive_cases",
    "build_sensitive_dataframe",
    "display_most_sensitive_cases",
    "plot_sensitivity_heatmap",
    "sort_case_sensitivities",
    "display_dataframe",
]

# Former sub-modules (calins.methods, calins.classes, ...) are still reachable through the
# deprecated ``calins.src`` compatibility package.
_DEPRECATED_MODULES = {
    "methods",
    "classes",
    "plots",
    "logs",
    "errors",
    "class_plot_helpers",
}

# Names formerly exported at the top level that now live in an internal module.
_DEPRECATED_NAMES = {
    "log_exec": "calins._logging",
    "warn": "calins._logging",
    "write_and_print": "calins._logging",
    "color_map_reac": "calins.plotting.figures",
    "plot_integrals_per_iso_reac": "calins.plotting.figures",
    "plot_profiles_per_iso_reac": "calins.plotting.figures",
    "plot_matrix_integrals_per_iso_reac": "calins.plotting.figures",
    "plot_submatrix": "calins.plotting.figures",
    "plot_specific_covariance_matrix": "calins.plotting.figures",
    "html_setup": "calins.reporting.html",
    "create_html_tabs": "calins.reporting.html",
    "create_html_tip": "calins.reporting.html",
    "apply_interactive_report_layout": "calins.reporting.html",
    "create_html_table": "calins.reporting.html",
}


def __getattr__(name):
    if name in _DEPRECATED_MODULES:
        return importlib.import_module(f"calins.src.{name}")
    if name in _DEPRECATED_NAMES:
        module = _DEPRECATED_NAMES[name]
        warnings.warn(
            f"'calins.{name}' is deprecated, use '{module}.{name}' instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(importlib.import_module(module), name)
    raise AttributeError(f"module 'calins' has no attribute '{name}'")


def __dir__():
    return sorted(set(globals()) | _DEPRECATED_MODULES)
