"""Step 2. Which Gaia DR4 sources lie within 10 000 au of each central star?

Question: what are all the sources in the cone around every central star?

Cone radius in arcsec = 10 * parallax (mas): 10 000 au at a distance of 1000/parallax pc.
ALL sources in the cone are taken, with no parallax filter: step 3 does the selection.
Completeness check: for every batch of cones a separate COUNT(*) with the same condition;
the number of rows has to be the same. A batch that fails (60 s timeout) is split in two.

Inputs: out/t1_primaries.csv; Gaia archive (or the saved answers in raw/).
Outputs: out/t2_cone_sources.csv (111 626 sources), out/s2_summary.json.
Run: python s2_neighbours.py   (from selection/)
run_cones(centres, tag) also works for other centres: the --live mode of the
dr4-multiples command calls it. No other script of this folder does.
"""
import csv, json, math, os, sys
from gtap import tap_many, OUT, TapError

COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        "phot_g_mean_mag, bp_rp, ruwe, radial_velocity, radial_velocity_error")


def angsep(ra1, de1, ra2, de2):
    """angular distance in arcsec (haversine formula)"""
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    a = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2) ** 2
    return math.degrees(2 * math.asin(min(1.0, math.sqrt(a)))) * 3600


def _cond(c):
    s = "1=CONTAINS(POINT(ra,dec),CIRCLE(%.9f,%.9f,%.9f))" % (c["ra"], c["dec"], c["radius"] / 3600)
    return f"({s} AND {c['cond']})" if c.get("cond") else s


def _queries(cs, tag, extra, count=True):
    where = "(" + " OR ".join(_cond(c) for c in cs) + ")" + extra
    if not count:  # no control COUNT (completeness: no error and fewer than 50 000 rows)
        return [None, (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE {where}", tag, dict(expect_cols=["source_id"], tries=2))]
    return [(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE {where}", tag + "_count", dict(tries=2)),
            (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE {where}", tag, dict(expect_cols=["source_id"], tries=2))]


def run_cones(centres, tag, batch=20, extra="", count=True):
    """centres: list of dict(id, ra, dec, radius[arcsec]). Returns
    ({id: [rows in the cone, with the field sep]}, {id: error}). Batches run in 4 threads;
    a batch with an error or an incomplete answer is split in two, a single cone with an error
    is written to the errors."""
    found, errors = {}, {}
    pending = [centres[i:i + batch] for i in range(0, len(centres), batch)]
    while pending:
        jobs = [q for cs in pending for q in _queries(cs, tag, extra, count)]
        got = iter(tap_many([j for j in jobs if j is not None]))
        res = [next(got) if j is not None else None for j in jobs]
        nxt = []
        for k, cs in enumerate(pending):
            cnt, rows = res[2 * k], res[2 * k + 1]
            err = cnt if isinstance(cnt, Exception) else rows if isinstance(rows, Exception) else None
            if err is None and cnt is not None and len(rows) != int(cnt[0]["n"]):
                err = TapError(f"incomplete answer: {len(rows)} rows of {cnt[0]['n']}")
            if err is not None:
                if len(cs) > 1:
                    h = len(cs) // 2; nxt += [cs[:h], cs[h:]]
                else:
                    errors[cs[0]["id"]] = str(err)[:300]
                continue
            for c in cs:
                found[c["id"]] = [dict(g, sep=s) for g in rows
                                  for s in [angsep(c["ra"], c["dec"], float(g["ra"]), float(g["dec"]))]
                                  if s <= c["radius"]]
        print(f"{tag}: done {len(found)}/{len(centres)} cones, {len(nxt)} batches to retry, {len(errors)} errors", flush=True)
        pending = nxt
    return found, errors


if __name__ == "__main__":
    P = list(csv.DictReader(open(os.path.join(OUT, "t1_primaries.csv"))))
    cen = [dict(id=p["source_id"], ra=float(p["ra"]), dec=float(p["dec"]), radius=10 * float(p["parallax"]))
           for p in P]
    found, errors = run_cones(cen, "s2_cone")
    with open(os.path.join(OUT, "t2_cone_sources.csv"), "w") as f:
        w = None
        for pid in sorted(found):
            for g in sorted(found[pid], key=lambda g: g["source_id"]):
                if g["source_id"] == pid:
                    continue
                row = dict(a_id=pid, **{("b_" + k if k != "sep" else "sep"): v for k, v in g.items()})
                if w is None:
                    w = csv.DictWriter(f, fieldnames=list(row.keys())); w.writeheader()
                w.writerow(row)
    self_found = sum(1 for pid in found if any(g["source_id"] == pid for g in found[pid]))
    summ = dict(primaries=len(P), cones_answered=len(found), cones_failed=len(errors), errors=errors,
                primary_found_in_own_cone=self_found,
                cones_with_other_sources=sum(1 for pid in found if any(g["source_id"] != pid for g in found[pid])),
                other_sources_total=sum(sum(1 for g in v if g["source_id"] != pid) for pid, v in found.items()))
    json.dump(summ, open(os.path.join(OUT, "s2_summary.json"), "w"), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k != "errors"}, ensure_ascii=False))
