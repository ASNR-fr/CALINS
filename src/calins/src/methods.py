"""Deprecated alias of the CALINS functions, use ``calins`` (or ``calins.io``, ``calins.core``, ``calins.analysis``) instead."""

from . import _deprecated_module

_deprecated_module("calins.methods", "the top-level 'calins' functions")

from ..analysis.bias import calcul_bias  # noqa: E402,F401
from ..analysis.comparison import (  # noqa: E402,F401
    compare_row,
    compare_sensitivities,
    is_values_in_agreement,
)
from ..analysis.screening import (  # noqa: E402,F401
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
from ..analysis.similarity import (  # noqa: E402,F401
    calcul_Ck,
    calcul_E,
    calcul_G,
    calcul_G_CEA,
    calcul_SSR,
)
from ..analysis.uncertainty import calcul_uncertainty  # noqa: E402,F401
from ..constants import iso_z, iso_z_inv, reac_trad, reac_trad_inv  # noqa: E402,F401
from ..core.alignment import (  # noqa: E402,F401
    check_correspondences,
    check_dimmensions,
    get_common_iso_reac_list,
    make_cov_matrix,
    make_sensi_vectors,
    make_sensi_vectors_and_cov_matrix,
)
from ..core.nuclides import (  # noqa: E402,F401
    convert_iso_id_to_string,
    convert_iso_string_to_id,
    normalize_iso_reac,
)
from ..io.covariances import (  # noqa: E402,F401
    format_comac_to_dataframe,
    format_gendf_to_dataframe,
    format_scale_binary_to_dataframe,
    format_scale_corr_to_dataframe,
    format_scale_txt_to_dataframe,
    format_xlsx_to_dataframe,
)
from ..io.sdf import (
    condense_binning,
    condense_sdf,
    format_sensi_to_dataframe,
)  # noqa: E402,F401
