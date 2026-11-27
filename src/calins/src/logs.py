"""Deprecated alias, use ``calins.config`` (``verbose``, ``log_dir``) instead.

``logs.VERBOSE`` and ``logs.LOG_DIR`` are redirected to ``calins.config.verbose`` and
``calins.config.log_dir``.
"""

from . import _deprecated_module, _proxy_config

_deprecated_module("calins.logs", "'calins.config'")

from .._logging import log_exec, warn, write_and_print, write_in_log  # noqa: E402,F401

_proxy_config(__name__, {"VERBOSE": "verbose", "LOG_DIR": "log_dir"})
