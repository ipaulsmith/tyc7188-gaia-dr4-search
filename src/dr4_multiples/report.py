"""Text and JSON output of one system record."""
from __future__ import annotations

import json


def _fmt_sep(x) -> str:
    return "" if x is None else f"{x:.1f}"


def _table(rows: list, right: set) -> list:
    widths = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    lines = []
    for r in rows:
        cells = [c.rjust(w) if i in right else c.ljust(w) for i, (c, w) in enumerate(zip(r, widths))]
        lines.append("  ".join(cells).rstrip())
    return lines


def _stars(n: int) -> str:
    return f"{n} star" if n == 1 else f"{n} stars"


def to_text(rec: dict) -> str:
    out = []
    if rec.get("system_number") is not None:
        total = f" of {rec['systems_in_list']}" if rec.get("systems_in_list") else ""
        out.append(f"Candidate system {rec['system_number']}{total} in the published list (Gaia DR4, version 1)")
    elif rec.get("no_wide_companion"):
        out.append("No candidate system: no star within 10 000 au passes the pair rule")
    else:
        out.append("Candidate system from a live query of the Gaia DR4 archive")
    out.append(f"Stars counted: {rec['stars_counted']}")
    out.append(f"Central star: Gaia DR4 {rec['central_star']}")
    asked = rec["asked_source_id"]
    if asked != rec["central_star"]:
        role = next((m["role"] for m in rec["members"] if m["gaia_dr4_source_id"] == asked), "")
        out.append(f"Asked for: Gaia DR4 {asked} ({role})")
    out.append("")
    table = [["Gaia DR4 source id", "role", "stars", "why", "sep, au", "flags"]]
    for m in rec["members"]:
        table.append([m["gaia_dr4_source_id"], m["role"], str(m["stars_counted"]), m["count_basis"],
                      _fmt_sep(m["separation_au"]), ", ".join(m["flags"]) or "-"])
    out += _table(table, right={2, 4})
    orbits = [(m["gaia_dr4_source_id"], m["gaia_orbits"]) for m in rec["members"] if m["gaia_orbits"]]
    if orbits:
        out.append("")
        out.append("Orbit solutions in Gaia DR4 (P in days):")
        out += [f"  {sid}: {txt}" for sid, txt in orbits]
    out.append("")
    out.append(f"Without members flagged as unreliable astrometry: {_stars(rec['stars_counted_without_unreliable_members'])}")
    out.append(f"If acceleration alone adds no star: {_stars(rec['stars_counted_without_acceleration_only'])}")
    out.append(f"Data: {rec['data']}")
    for note in rec.get("notes", []):
        out.append(f"Note: {note}")
    out.append(f"Note: {rec['vetting']}")
    return "\n".join(out)


def to_json(rec: dict) -> str:
    return json.dumps(rec, indent=2, ensure_ascii=False)
