"""Offline answers from the published candidate list, `candidates_final.csv`."""
from __future__ import annotations

import csv
from pathlib import Path

LIST_FILE = "candidates_final.csv"

# The two systems at the top of the list. The package README says:
# "Only the two top systems were checked by hand."
HAND_CHECKED_SYSTEMS = (1, 2)

LINE_AUTOMATIC = "automatic selection, not checked one by one"
LINE_HAND_CHECKED = "one of the two top systems of the list, checked by hand for the paper"

ROLE_NAMES = {"primary": "central star", "neighbour": "neighbour", "resolved pair partner": "resolved pair partner"}


class NotInList(LookupError):
    """The source id is not a member of any system of the published list."""


def read_list(root: Path) -> list:
    with open(Path(root) / LIST_FILE, newline="") as f:
        return list(csv.DictReader(f))


def find_rows(rows: list, source_id: str) -> list:
    """All rows of the system that has `source_id` as a member."""
    hit = [r for r in rows if r["member"] == source_id]
    if not hit:
        raise NotInList(source_id)
    number = hit[0]["system"]
    return [r for r in rows if r["system"] == number]


def _num(x):
    return float(x) if x not in ("", None) else None


def _flag(x):
    return {"true": True, "false": False}.get(x)


def member_record(r: dict) -> dict:
    flags = []
    if r["unreliable_astrometry"] == "true":
        flags.append("unreliable astrometry")
    if r["count_basis"] == "acceleration only":
        flags.append("acceleration only")
    if r["in_gaia_source"] != "1":
        flags.append("not in gaia_source")
    return dict(
        gaia_dr4_source_id=r["member"],
        role=ROLE_NAMES.get(r["role"], r["role"]),
        stars_counted=int(r["bodies_from_member"]),
        count_basis=r["count_basis"],
        gaia_orbits=r["nss"],
        separation_au=_num(r["sep_au"]),
        parallax_mas=_num(r["parallax"]),
        parallax_error_mas=_num(r["parallax_error"]),
        g_mag=_num(r["G"]),
        ruwe=_num(r["ruwe"]),
        in_gaia_source=r["in_gaia_source"] == "1",
        unreliable_astrometry=_flag(r["unreliable_astrometry"]),
        astrometry_origin=r["astrometry_origin"],
        flags=flags,
    )


def system_record(rows: list, asked: str, n_systems: int | None = None) -> dict:
    """One system as a plain dict. `rows` are text rows in the format of candidates_final.csv."""
    first = rows[0]
    number = int(first["system"])
    return dict(
        asked_source_id=asked,
        data="published list, version 1 (candidates_final.csv)",
        system_number=number,
        systems_in_list=n_systems,
        candidate=True,
        stars_counted=int(first["n_bodies"]),
        stars_counted_without_unreliable_members=int(first["n_bodies_after_cleaning"]),
        stars_counted_without_acceleration_only=int(first["n_bodies_without_acceleration"]),
        central_star=first["primary"],
        vetting=LINE_HAND_CHECKED if number in HAND_CHECKED_SYSTEMS else LINE_AUTOMATIC,
        notes=[],
        members=[member_record(r) for r in rows],
    )


def lookup(root: Path, source_id: str) -> dict:
    """The system of the published list that has `source_id` as a member."""
    rows = read_list(root)
    mine = find_rows(rows, source_id)
    return system_record(mine, source_id, n_systems=len({r["system"] for r in rows}))
