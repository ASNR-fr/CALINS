"""Static data of CALINS: reaction and isotope identifiers, package data directory."""

import json
import os

from ._logging import write_and_print
from .exceptions import UserInputError

__all__ = [
    "DATA_DIR",
    "reac_trad",
    "reac_trad_inv",
    "iso_z",
    "iso_z_inv",
    "register_reaction",
]

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

with open(os.path.join(DATA_DIR, "reac_id.json")) as _f:
    reac_trad = json.load(_f)
reac_trad_inv = {val: key for key, val in reac_trad.items()}

with open(os.path.join(DATA_DIR, "iso_id.json")) as _f:
    iso_z = json.load(_f)
iso_z_inv = {val: key for key, val in iso_z.items()}


def register_reaction(reac_id: int, name: str, overwrite: bool = False):
    """
    Register a reaction identifier (ENDF MT number) and its name in ``reac_trad`` / ``reac_trad_inv``.

    Only the registered reactions are read from the sensitivity (.sdf) and COVERX text files and
    used by default in the calculations; the other ones are ignored with a warning. The
    registration lasts for the current Python session: call this function before reading the files.

    Parameters
    ----------
    reac_id : int
        [Required] Reaction identifier (e.g. 17 for N,3N).
    name : str
        [Required] Reaction name (stored in upper case), usable wherever a reaction can be given by name.
    overwrite : bool, optional
        Allow replacing the name of an already registered identifier (or the identifier of an
        already registered name). Defaults to False.

    Examples
    --------
    >>> import calins as cl
    >>> cl.register_reaction(17, "N,3N")
    """
    if isinstance(reac_id, bool) or not isinstance(reac_id, int):
        raise UserInputError(
            f"The reaction identifier '{reac_id}' should be an integer."
        )
    if not isinstance(name, str) or not name.strip():
        raise UserInputError(
            f"The reaction name '{name}' should be a non-empty string."
        )
    key, name = str(reac_id), name.strip().upper()

    if reac_trad.get(key) == name:
        return
    if not overwrite:
        if key in reac_trad:
            raise UserInputError(
                f"The reaction identifier {reac_id} is already registered as '{reac_trad[key]}'. Use overwrite=True to rename it."
            )
        if name in reac_trad_inv:
            raise UserInputError(
                f"The reaction name '{name}' is already registered for the identifier {reac_trad_inv[name]}. Use overwrite=True to reassign it."
            )

    # The dictionaries are modified in place: they are shared by every CALINS module
    if key in reac_trad:
        reac_trad_inv.pop(reac_trad[key], None)
    if name in reac_trad_inv:
        reac_trad.pop(reac_trad_inv[name], None)
    reac_trad[key] = name
    reac_trad_inv[name] = key
    write_and_print(f"Reaction {reac_id} registered as '{name}'.")
