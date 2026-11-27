"""Deprecated alias, use ``calins.plotting.helpers`` instead."""

from . import _deprecated_module

_deprecated_module("calins.class_plot_helpers", "'calins.plotting.helpers'")

from ..plotting.helpers import *  # noqa: E402,F401,F403
