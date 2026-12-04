"""The steps of the published pipeline that this package needs as functions.

Imported from the published scripts (see `published.py`): the pair rule, the star
count per source, the grouping of pairs into systems, the angular separation.

Re-implemented here, because the published script does its work at import time:

- `select_companions`  the loop of `selection/s3_select.py`
- `orbit_text`, `count_basis`, `candidate_rows`  the table assembly of `selection/s9_candidates.py`
- `NSS_QUERIES`, `SOURCE_QUERY`  the query texts of `selection/s4_nss.py` and `selection/s9_candidates.py`

The tests in `tests/test_rules.py` compare each of them with the published outputs.
"""
from __future__ import annotations

import csv
import io
from pathlib import Path

from . import published

# Column order of candidates_final.csv.
COLUMNS = [
    "system", "n_bodies", "primary", "member", "role", "bodies_from_member", "count_basis", "nss",
    "sep_au", "parallax", "parallax_error", "G", "in_gaia_source", "unreliable_astrometry", "ruwe",
    "astrometry_origin", "kept_after_cleaning", "n_bodies_after_cleaning", "n_bodies_without_acceleration",
]

# Query texts of selection/s4_nss.py, one per Gaia DR4 table. `{}` takes a list of source ids.
NSS_QUERIES = {
    "two": "SELECT source_id, solution_type, period, significance, flags FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({})",
    "multi": "SELECT source_id, solution_type, period, period2, significance, flags FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({})",
    "acc": "SELECT source_id, solution_type FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({})",
    "ecl": "SELECT source_id, frequency, derived_primary_ecl_depth, global_ranking FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({})",
    "rp": "SELECT source_id, source_id_secondary, solution_type, separation FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({})",
    "rp_as_secondary": "SELECT source_id_secondary AS source_id, source_id AS source_id_primary, solution_type, separation FROM gaiadr4.nss_resolved_pair WHERE source_id_secondary IN ({})",
    "strict": "SELECT source_id, strict_sample FROM gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0 WHERE source_id IN ({})",
}

# Query text of selection/s9_candidates.py (two adjacent string literals there). `{}` takes a list of source ids.
SOURCE_QUERY_HEAD = ("SELECT source_id, ra, dec, parallax, parallax_error, ruwe, unreliable_astrometry, "
                     "astrometry_origin, phot_g_mean_mag ")
SOURCE_QUERY_TAIL = "FROM gaiadr4.gaia_source WHERE source_id IN ({})"
SOURCE_QUERY = SOURCE_QUERY_HEAD + SOURCE_QUERY_TAIL


def select_companions(root: Path, centre: dict, neighbours: list) -> list:
    """Neighbours that pass the pair rule of the paper (El-Badry, Rix & Heintz 2021).

    centre:     row of gaia_source for the central star (values as text, as in the archive answer)
    neighbours: rows of gaia_source inside the cone, each with `sep` in arcsec
    Returns the accepted rows, each as dict(a_id, b_id, sep_arcsec, sep_au).
    Same loop as selection/s3_select.py, main rule variant only.
    """
    crit = published.load(root).crit
    out = []
    for b in neighbours:
        if b["source_id"] == centre["source_id"]:
            continue  # the cone contains the central star itself
        sep = float(b["sep"])
        ok, _why, _dmu, _lim = crit.check(centre, b, sep, crit.MAIN)
        if ok:
            out.append(dict(a_id=centre["source_id"], b_id=b["source_id"], sep_arcsec=round(sep, 4),
                            sep_au=round(sep * 1000 / float(centre["parallax"]), 1)))
    return out


def orbit_text(entry: dict) -> str:
    """Orbit solutions of one source as text, e.g. 'SB2 P=17.434'. Periods in days."""
    sol = [(x["solution_type"], x.get("period", ""), x.get("period2", ""))
           for x in entry.get("multi", []) + entry.get("two", [])]
    return "; ".join(f"{t} P={float(p):.3f}" + (f"+{float(p2):.3f}" if p2 else "") if p else t
                     for t, p, p2 in sol)


def count_basis(role: str, n: int, why: list) -> str:
    """Why a member counts for `n` stars. `why` is the reason list of the published `bodies()`."""
    if role == "resolved pair partner":
        return "listed in nss_resolved_pair"
    if n == 3:
        return "two orbits"
    if any("acceleration only" in w for w in why):
        return "acceleration only"
    if any("eclipsing binary" in w for w in why):
        return "eclipsing binary"
    if n == 2:
        return "one orbit"
    return "single source"


def candidate_rows(groups: list, src: dict, s4, angsep, first_number: int = 1) -> list:
    """Rows of candidates_final.csv for the given systems.

    groups: rows as returned by the published `s4_count.count(variant, "dedup")`
    src:    {source_id: row of gaia_source with the columns of SOURCE_QUERY}
    s4:     the published module, inside `published.counting(...)`
    angsep: the published `s2_neighbours.angsep`
    """
    out = []
    for k, r in enumerate(groups, first_number):
        listed = r["member_ids"].split()
        extra = r["rp_extra"].split()
        a = src[listed[0]]
        plx_a = float(a["parallax"])
        rows, tot_clean, tot_noacc = [], 0, 0
        members = ([("primary", listed[0])] + [("neighbour", x) for x in listed[1:]]
                   + [("resolved pair partner", x) for x in extra])
        for role, s in members:
            g = src.get(s)
            if role == "resolved pair partner":
                n, why, n_noacc = 1, [], 1
            else:
                n, why = s4.bodies(s, "dedup")[:2]
                n_noacc = s4.bodies(s, "noacc")[0]
            tot_noacc += n_noacc
            sep_au = (round(angsep(float(a["ra"]), float(a["dec"]), float(g["ra"]), float(g["dec"])) * 1000 / plx_a, 1)
                      if g else "")
            unreliable = (g or {}).get("unreliable_astrometry", "")
            clean = g is not None and unreliable != "true"
            tot_clean += n if clean else 0
            rows.append(dict(
                system=k, n_bodies=r["n_bodies"], primary=listed[0], member=s, role=role,
                bodies_from_member=n, count_basis=count_basis(role, n, why),
                nss=orbit_text(s4.info.get(s, {})), sep_au=sep_au,
                parallax=(g or {}).get("parallax", ""), parallax_error=(g or {}).get("parallax_error", ""),
                G=(g or {}).get("phot_g_mean_mag", ""), in_gaia_source=int(g is not None),
                unreliable_astrometry=unreliable, ruwe=(g or {}).get("ruwe", ""),
                astrometry_origin=(g or {}).get("astrometry_origin", ""), kept_after_cleaning=int(clean)))
        for row in rows:
            row["n_bodies_after_cleaning"] = tot_clean
            row["n_bodies_without_acceleration"] = tot_noacc
        out.extend(rows)
    return out


def rows_to_csv(rows: list) -> str:
    """The rows as CSV text, written the way selection/s9_candidates.py writes them."""
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLUMNS)
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def as_text_rows(rows: list) -> list:
    """The rows with every value as text, as `csv.DictReader` would return them."""
    return list(csv.DictReader(io.StringIO(rows_to_csv(rows))))
