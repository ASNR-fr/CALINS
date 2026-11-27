"""Isotope / reaction identifier conversions."""

import re

from .._logging import warn
from ..constants import iso_z, iso_z_inv, reac_trad_inv
from ..exceptions import UserInputError

__all__ = [
    "convert_iso_id_to_string",
    "convert_iso_string_to_id",
    "normalize_iso_reac",
]


def convert_iso_id_to_string(iso_id):
    """
    Convert an isotope ID to its corresponding string representation.
    It uses the dictionary iso_z_inv to map the isotope atomic number to its corresponding string.

    Parameters
    ----------
    iso_id : int or str
        The isotope ID to convert.

    Returns
    -------
    str
        The corresponding isotope string representation.
    """
    if isinstance(iso_id, str):
        iso_id = int(iso_id)

    try:
        iso_str = iso_z_inv[int(iso_id / 1000)] + str(int(str(iso_id)[-3:]))
    except:
        warn(
            f"Isotope ID '{iso_id}' is not assigned to any know isotope name, or is not a type str or int"
        )
        iso_str = str(iso_id)

    return iso_str


def convert_iso_string_to_id(iso_str):
    """
    Convert an isotope string to its corresponding ID.
    The string can be in the format 'A-1' or 'A1' (e.g., 'U-235', 'U235').
    It uses the dictionary iso_z to map the isotope to its corresponding atomic number.

    Parameters
    ----------
    iso_str : str
        The isotope string to convert.

    Returns
    -------
    int
        The corresponding isotope ID.
    """

    try:
        [(z, a)] = re.findall("([A-Za-z]+)-?([0-9]+)", iso_str)
        z = z.upper()
        z = iso_z[z]
        id = z * 1000 + int(a)

    except:
        raise UserInputError(
            f"Isotope '{iso_str}' is not assigned to any know isotope name, or should be an int if its an isotope ID, or is not a type str if its an isotope name."
        )

    return id


def normalize_iso_reac(iso_reac):
    """
    Normalize an isotope-reaction pair to integer identifiers.

    Parameters
    ----------
    iso_reac : tuple
        Tuple ``(iso, reac)`` where ``iso`` can be an isotope ID (int) or
        isotope name (str, e.g. ``"U235"``), and ``reac`` can be a reaction
        ID (int) or reaction label (str, e.g. ``"FISSION"``).

    Returns
    -------
    tuple
        Normalized tuple ``(iso_id, reac_id)`` with integer identifiers.

    Raises
    ------
    UserInputError
        If the isotope or reaction cannot be interpreted.
    """
    iso, reac = iso_reac

    if isinstance(iso, str):
        iso = convert_iso_string_to_id(iso)
    elif not isinstance(iso, int):
        raise UserInputError(
            f"The isotope '{iso}' should be an integer or a recognized isotope string."
        )

    if not isinstance(reac, int):
        reac_key = str(reac).upper()
        if reac_key not in reac_trad_inv:
            raise UserInputError(f"The reaction '{reac}' is not recognized.")
        reac = int(reac_trad_inv[reac_key])

    return (iso, reac)
