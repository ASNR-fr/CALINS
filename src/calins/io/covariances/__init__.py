"""Nuclear data covariance file parsers.

All the parsers return a :class:`~calins.datatypes.CovarianceData`
(``cov_dataf``, ``e_bins``, ``group_nb``, ``header``). :func:`read_covariances` dispatches a
file to the right parser from its format name (or detects it).
"""

from ...exceptions import UserInputError
from .comac import format_comac_to_dataframe
from .coverx import (
    format_scale_binary_to_dataframe,
    format_scale_corr_to_dataframe,
    format_scale_txt_to_dataframe,
)
from .gendf import format_gendf_to_dataframe
from .xlsx import format_xlsx_to_dataframe

__all__ = [
    "FORMATS",
    "detect_format",
    "read_covariances",
    "format_comac_to_dataframe",
    "format_gendf_to_dataframe",
    "format_scale_binary_to_dataframe",
    "format_scale_corr_to_dataframe",
    "format_scale_txt_to_dataframe",
    "format_xlsx_to_dataframe",
]


def _coverx_big_endian(input_path):
    return format_scale_binary_to_dataframe(input_path, big_endian=True)


#: Format name -> parser (called with the input path only).
FORMATS = {
    "coverx": format_scale_binary_to_dataframe,
    "coverx_old": _coverx_big_endian,
    "coverx_text": format_scale_txt_to_dataframe,
    "coverx_txt": format_scale_txt_to_dataframe,
    "comac": format_comac_to_dataframe,
    "gendf": format_gendf_to_dataframe,
    "xlsx": format_xlsx_to_dataframe,
}


def detect_format(input_path):
    """Detect the format of a covariance file from its path."""
    input_path = str(input_path)
    if input_path.endswith(".xlsx"):
        return "xlsx"
    elif "scale" in input_path or "SCALE" in input_path:
        if "txt" in input_path:
            return "coverx_text"
        elif "44groupcov" in input_path:
            return "coverx_old"
        return "coverx"
    elif "comac" in input_path.lower():
        return "comac"
    elif "gendf" in input_path.lower() or "endf" in input_path.lower():
        return "gendf"
    elif "tendl" in input_path.lower():
        return "tendl"
    raise UserInputError(
        "Could not detect the format of the covariance file. Please specify the format explicitly among 'coverx', 'coverx_old', 'coverx_text', 'comac', 'gendf', or 'xlsx'."
    )


def read_covariances(input_path, format="auto"):
    """Read a covariance file with the parser of ``format`` (``"auto"`` to detect it from the path).

    Returns
    -------
    CovarianceData
    """
    format = format.lower()
    if format == "auto":
        format = detect_format(input_path)
    if format == "tendl":
        raise UserInputError("TENDL format is not yet implemented.")
    if format not in FORMATS:
        raise UserInputError(
            f"Format must be either 'coverx', 'coverx_old', 'coverx_txt', 'comac', 'gendf', or 'xlsx', but was provided as {format}"
        )
    return FORMATS[format](input_path)
