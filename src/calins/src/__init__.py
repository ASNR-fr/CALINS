"""Deprecated compatibility package.

The former modules ``calins.src.{methods, classes, plots, logs, errors, class_plot_helpers, version}``
(also reachable as ``calins.methods``, ``calins.classes``, ...) are kept as thin aliases of the new
modules. They emit a :class:`DeprecationWarning` and will be removed in a future version.
"""

import sys
import types
import warnings

from ..config import config


def _deprecated_module(old, new):
    # warnings.warn already ignores the importlib bootstrap frames when counting the stack level
    frame = sys._getframe(1)
    stacklevel = 2
    while frame is not None:
        filename = frame.f_code.co_filename
        in_importlib = "importlib" in filename
        if not in_importlib and not frame.f_globals.get("__name__", "").startswith(
            "calins"
        ):
            break
        if not (in_importlib and "_bootstrap" in filename):
            stacklevel += 1
        frame = frame.f_back
    warnings.warn(
        f"'{old}' is deprecated and will be removed in a future version, use {new} instead.",
        DeprecationWarning,
        stacklevel=stacklevel,
    )


def _proxy_config(module_name, mapping):
    """Redirect module attributes (e.g. ``logs.VERBOSE``) to ``calins.config`` options."""

    class _ConfigProxyModule(types.ModuleType):
        def __getattr__(self, name):
            if name in mapping:
                return getattr(config, mapping[name])
            raise AttributeError(f"module '{module_name}' has no attribute '{name}'")

        def __setattr__(self, name, value):
            if name in mapping:
                setattr(config, mapping[name], value)
            else:
                super().__setattr__(name, value)

    sys.modules[module_name].__class__ = _ConfigProxyModule
