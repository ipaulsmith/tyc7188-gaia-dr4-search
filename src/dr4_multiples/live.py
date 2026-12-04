"""`system <id> --live`: the rules of the paper applied to any Gaia DR4 source.

Read-only queries of the public Gaia archive. Access, retries and the cache on disk
are those of the published `selection/gtap.py`; the cache folder is moved outside the
repository (see `paths.cache_dir`).

Steps, in the order of the published pipeline:

1. the row of the star in `gaiadr4.gaia_source`;
2. every source within 10 000 au on the sky (radius in arcsec = 10 x parallax in mas),
   with the published `run_cones`;
3. the pair rule (`rules.select_companions`, published `crit.check`);
4. the NSS tables for the star and the accepted neighbours (`rules.NSS_QUERIES`);
5. the star count (published `s4_count.count`, mode "dedup");
6. quality flags from `gaia_source` and the table row of every member (`rules.candidate_rows`).

One difference from the published search: the search is run around one star. The
published search merges the groups of central stars that share a member. In the
published list no system has two central stars, so for its 244 systems the two give
the same members.
"""
from __future__ import annotations

import contextlib
import csv
import io
from pathlib import Path

from . import catalog, paths, published, rules

AU_RADIUS_PER_MAS = 10.0  # 10 000 au at 1000/parallax pc = 10 x parallax arcsec

NOTE_OUTSIDE = "outside the sample of the paper, same rules applied, not part of the published list"


class LiveError(RuntimeError):
    """The live question cannot be answered for this source."""


def _all(results: list) -> list:
    rows = []
    for res in results:
        if isinstance(res, Exception):
            raise LiveError(f"Gaia archive query failed: {res}")
        rows.extend(res)
    return rows


def _batches(ids: list, n: int = 100):
    for k in range(0, len(ids), n):
        yield ",".join(ids[k:k + n])


def sample_ids(root: Path) -> set:
    """The 2077 central stars of the paper."""
    with open(Path(root) / "selection" / "out" / "t1_primaries.csv", newline="") as f:
        return {r["source_id"] for r in csv.DictReader(f)}


def nss_info(gtap, ids: list) -> dict:
    """NSS data of the given sources, in the layout of selection/out/t4_info.json."""
    jobs, keys = [], []
    for key, tmpl in rules.NSS_QUERIES.items():
        for chunk in _batches(ids):
            jobs.append((tmpl.format(chunk), "live_nss_" + key, dict(expect_cols=["source_id"])))
            keys.append(key)
    info = {i: {} for i in ids}
    for key, res in zip(keys, gtap.tap_many(jobs)):
        if isinstance(res, Exception):
            raise LiveError(f"Gaia archive query failed: {res}")
        for row in res:
            info[row["source_id"]].setdefault(key, []).append(row)
    return info


def _logged(cache: Path) -> int:
    """Number of queries the archive has answered so far, from the query log in the cache folder."""
    log = Path(cache) / "queries.jsonl"
    if not log.is_file():
        return 0
    with open(log) as f:
        return sum(1 for _ in f)


def live_system(root: Path, source_id: str, cache: Path, fresh: bool = False) -> dict:
    """Apply the rules of the paper to one Gaia DR4 source and return a system record."""
    root = Path(root)
    if paths.is_inside(Path(cache), root):
        raise LiveError(f"The cache folder {cache} is inside the repository. Choose a folder outside it.")
    sent_before = _logged(cache)
    with published.archive(root, cache, fresh) as mods:
        gtap, s2 = mods.gtap, mods.s2_neighbours
        seed = _all(gtap.tap_many([(f"SELECT {s2.COLS} FROM gaiadr4.gaia_source WHERE source_id = {source_id}",
                                    "live_seed", dict(expect_cols=["source_id"]))]))
        if not seed:
            raise LiveError(f"Gaia DR4 {source_id} is not in gaiadr4.gaia_source.")
        centre = seed[0]
        plx = gtap.fnum(centre["parallax"])
        if plx is None or plx <= 1:
            shown = "no parallax" if plx is None else f"parallax {plx:.3f} mas"
            raise LiveError(
                f"Gaia DR4 {source_id} has {shown}. The rules of the paper need a parallax above 1 mas: "
                "the search radius of 10 000 au is set from it and the pair rule rejects such stars."
            )
        cone = [dict(id=source_id, ra=float(centre["ra"]), dec=float(centre["dec"]),
                     radius=AU_RADIUS_PER_MAS * plx)]
        with contextlib.redirect_stdout(io.StringIO()):  # run_cones prints a progress line
            found, errors = s2.run_cones(cone, "live_cone")
        if errors:
            raise LiveError(f"Gaia archive cone query failed: {errors[source_id]}")
        neighbours = sorted(found[source_id], key=lambda g: g["source_id"])
        pairs = rules.select_companions(root, centre, neighbours)
        members = [source_id] + sorted(p["b_id"] for p in pairs)
        info = nss_info(gtap, members)

        with published.counting(root, info, pairs) as s4:
            if pairs:
                groups = [g for g in s4.count(mods.crit.MAIN, "dedup") if source_id in g["member_ids"].split()]
            else:  # a single star: the same sums as s4_count.count for a group of one
                n, _why, rp = s4.bodies(source_id, "dedup")
                extra = sorted({r[0] for r in rp if r[0] != source_id})
                groups = [dict(a_id=source_id, n_bodies=n + len(extra), member_ids=source_id,
                               rp_extra=" ".join(extra))]
            group = groups[0]
            ids = sorted(set(group["member_ids"].split() + group["rp_extra"].split()))
            src = {g["source_id"]: g for g in _all(gtap.tap_many(
                [(rules.SOURCE_QUERY.format(chunk), "live_src", dict(expect_cols=["source_id"]))
                 for chunk in _batches(ids)]))}
            rows = rules.as_text_rows(rules.candidate_rows([group], src, s4, s2.angsep))

    rec = catalog.system_record(rows, source_id)
    sent = _logged(cache) - sent_before
    rec["archive_queries_sent"] = sent
    rec["data"] = ("Gaia DR4 archive (gea.esac.esa.int), "
                   + (f"{sent} queries sent now" if sent else "answers saved earlier in the cache folder, "
                      "no query sent now (use --refresh to ask again)"))
    rec["system_number"] = None
    rec["systems_in_list"] = None
    rec["no_wide_companion"] = not pairs
    rec["sources_within_10000_au"] = len(neighbours) - 1
    rec["cache_folder"] = str(cache)

    listed = catalog.read_list(root)
    mine = [r for r in listed if r["member"] == source_id]
    in_sample = source_id in sample_ids(root)
    rec["in_paper_sample"] = in_sample
    rec["published_system_number"] = int(mine[0]["system"]) if mine else None
    rec["vetting"] = catalog.LINE_AUTOMATIC
    if in_sample:
        rec["notes"].append("one of the 2077 central stars of the paper")
        if mine:
            number = int(mine[0]["system"])
            rec["notes"].append(f"it is the central star of system {number} of the published list")
            if number in catalog.HAND_CHECKED_SYSTEMS:
                rec["vetting"] = catalog.LINE_HAND_CHECKED
        else:
            rec["notes"].append("the published list has no system for it")
    elif mine:
        rec["notes"].append(
            f"not a central star of the paper; it is a member of system {mine[0]['system']} of the published "
            "list (run without --live to see that system). Here the same rules were applied with this star "
            "as the centre, and this result is not part of the published list")
    else:
        rec["notes"].append(NOTE_OUTSIDE)
    if not pairs:
        rec["notes"].append("the paper lists only stars with at least one neighbour that passes the pair rule")
    return rec
