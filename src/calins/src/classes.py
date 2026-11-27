"""Deprecated alias of the CALINS classes, use ``calins.Case``, ``calins.NDCovariances``, ... instead.

``classes.OFFLINE_EXPORT`` is redirected to ``calins.config.offline_export``.
"""

from . import _deprecated_module, _proxy_config

_deprecated_module("calins.classes", "the top-level 'calins' classes")

from ..analysis.bias import Bias  # noqa: E402,F401
from ..analysis.uncertainty import Uncertainty  # noqa: E402,F401
from ..assimilation import Assimilation  # noqa: E402,F401
from ..case import Case  # noqa: E402,F401
from ..core.linalg import inv_spd as _inv_spd  # noqa: E402,F401
from ..covariances import NDCovariances  # noqa: E402,F401
from ..reporting.html import (
    HTML_end,
    HTML_intro,
    HTML_tab,
    block_margin,
    pkg_fullname,
)  # noqa: E402,F401

_proxy_config(__name__, {"OFFLINE_EXPORT": "offline_export"})
