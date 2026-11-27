"""Deprecated alias, use ``calins.plotting.figures`` and ``calins.reporting.html`` instead."""

from . import _deprecated_module

_deprecated_module(
    "calins.plots", "'calins.plotting.figures' / 'calins.reporting.html'"
)

from ..plotting.figures import (  # noqa: E402,F401
    color_map_reac,
    plot_integrals_per_iso_reac,
    plot_matrix_integrals_per_iso_reac,
    plot_profiles_per_iso_reac,
    plot_specific_covariance_matrix,
    plot_submatrix,
)
from ..reporting.html import (  # noqa: E402,F401
    HTML_end,
    HTML_intro,
    HTML_tab,
    apply_interactive_report_layout,
    create_html_table,
    create_html_tabs,
    create_html_tip,
    html_setup,
)
