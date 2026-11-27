"""Deprecated alias, use ``calins.exceptions`` (or the top-level ``calins`` exceptions) instead."""

from . import _deprecated_module

_deprecated_module("calins.errors", "'calins.exceptions'")

from ..exceptions import (  # noqa: E402,F401
    CalinsError,
    DimError,
    EmptyParsingError,
    MissingDataError,
    SensInputError,
    UserInputError,
)
