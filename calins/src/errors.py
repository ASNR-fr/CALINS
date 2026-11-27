from . import logs

__all__ = [
    "CalinsError",
    "EmptyParsingError",
    "DimError",
    "SensInputError",
    "UserInputError",
    "MissingDataError",
]


class CalinsError(Exception):
    """Base class of all CALINS exceptions. The message is written to the log file."""

    def __init__(self, msg):
        super().__init__(msg)
        logs.write_in_log(msg, "ERROR")


class EmptyParsingError(CalinsError):
    """Nothing could be extracted from an external file."""


class DimError(CalinsError):
    """Dimensions of matrices and vectors are not consistent."""


class SensInputError(CalinsError):
    """Invalid sensitivity input."""


class UserInputError(CalinsError):
    """User input data is of the wrong type or value."""


class MissingDataError(CalinsError):
    """Requested data does not exist."""
