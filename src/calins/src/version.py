"""Deprecated alias, use ``calins.__version__`` instead."""

from . import _deprecated_module

_deprecated_module("calins.src.version", "'calins.__version__'")

from ..version import __version__  # noqa: E402,F401
