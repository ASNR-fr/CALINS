"""Static data of CALINS: reaction and isotope identifiers, package data directory."""

import json
import os

__all__ = ["DATA_DIR", "reac_trad", "reac_trad_inv", "iso_z", "iso_z_inv"]

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

with open(os.path.join(DATA_DIR, "reac_id.json")) as _f:
    reac_trad = json.load(_f)
reac_trad_inv = {val: key for key, val in reac_trad.items()}

with open(os.path.join(DATA_DIR, "iso_id.json")) as _f:
    iso_z = json.load(_f)
iso_z_inv = {val: key for key, val in iso_z.items()}
