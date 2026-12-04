"""Step 9. The final list of candidate systems.

Question: which stars make up each of the 244 candidate systems, how many stars does
each member count for, and which members carry a quality warning?

Main variant of the rule (crit.MAIN), mode "dedup". The flags only mark members; the
count after cleaning (without members that are not in gaiadr4.gaia_source or that have
unreliable_astrometry = true) is given in separate columns.

Inputs: out/t4_systems_<main>_dedup.csv, out/t4_info.json; Gaia archive (or raw/).
Outputs: out/candidates_final.csv (244 systems, 501 rows; candidates_final.csv in the
package root is a copy), out/s9_summary.json.
Run: python s9_candidates.py   (from selection/)
"""
import csv, json, math, os
from collections import Counter
from gtap import tap_many, OUT
from s2_neighbours import angsep
import s4_count as S4
from crit import MAIN

TRI = S4.TRI
info = S4.info
rows_sys = list(csv.DictReader(open(os.path.join(OUT, f"t4_systems_{MAIN}_dedup.csv"))))
groups = []
for r in rows_sys:
    listed = r["member_ids"].split()
    extra = r["rp_extra"].split()
    groups.append((r, listed, extra))
ids = sorted({s for _, l, e in groups for s in l + e})
jobs = [(f"SELECT source_id, ra, dec, parallax, parallax_error, ruwe, unreliable_astrometry, astrometry_origin, phot_g_mean_mag "
         f"FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids[k:k + 100])})", "s9_src", dict(expect_cols=["source_id"]))
        for k in range(0, len(ids), 100)]
src = {}
for res in tap_many(jobs):
    if isinstance(res, Exception):
        raise res
    for g in res:
        src[g["source_id"]] = g


def orbit_desc(s):
    i = info.get(s, {})
    sol = [(x["solution_type"], x.get("period", ""), x.get("period2", "")) for x in i.get("multi", []) + i.get("two", [])]
    return "; ".join(f"{t} P={float(p):.3f}" + (f"+{float(p2):.3f}" if p2 else "") if p else t for t, p, p2 in sol)


out, before, after, noacc = [], Counter(), Counter(), Counter()
for k, (r, listed, extra) in enumerate(groups, 1):
    a = src.get(listed[0]); plx_a = float(a["parallax"])
    tot_clean = 0; tot_noacc = 0
    for role, s in [("primary", listed[0])] + [("neighbour", x) for x in listed[1:]] + [("resolved pair partner", x) for x in extra]:
        g = src.get(s)
        n, why = (S4.bodies(s, "dedup")[:2]) if role != "resolved pair partner" else (1, [])
        n_noacc = S4.bodies(s, "noacc")[0] if role != "resolved pair partner" else 1
        basis = ("listed in nss_resolved_pair" if role == "resolved pair partner" else "two orbits" if n == 3 else
                 "acceleration only" if any("acceleration only" in w for w in why) else
                 "eclipsing binary" if any("eclipsing binary" in w for w in why) else "one orbit" if n == 2 else "single source")
        tot_noacc += n_noacc
        sep_au = round(angsep(float(a["ra"]), float(a["dec"]), float(g["ra"]), float(g["dec"])) * 1000 / plx_a, 1) if g else ""
        flags = dict(in_gaia_source=int(g is not None),
                     unreliable_astrometry=(g or {}).get("unreliable_astrometry", ""),
                     ruwe=(g or {}).get("ruwe", ""),
                     astrometry_origin=(g or {}).get("astrometry_origin", ""))
        clean = g is not None and flags["unreliable_astrometry"] != "true"
        tot_clean += n if clean else 0
        out.append(dict(system=k, n_bodies=r["n_bodies"], primary=listed[0], member=s, role=role, bodies_from_member=n, count_basis=basis,
                        nss=orbit_desc(s), sep_au=sep_au, parallax=(g or {}).get("parallax", ""),
                        parallax_error=(g or {}).get("parallax_error", ""), G=(g or {}).get("phot_g_mean_mag", ""),
                        **flags, kept_after_cleaning=int(clean)))
    for o in out:
        if o["system"] == k:
            o["n_bodies_after_cleaning"] = tot_clean; o["n_bodies_without_acceleration"] = tot_noacc
    before[int(r["n_bodies"])] += 1; after[tot_clean] += 1; noacc[tot_noacc] += 1
with open(os.path.join(OUT, "candidates_final.csv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
summ = dict(systems=len(groups), members=len(out), by_bodies_before=dict(sorted(before.items())),
            by_bodies_after_cleaning=dict(sorted(after.items())),
            by_bodies_without_acceleration=dict(sorted(noacc.items())), main_variant=MAIN,
            members_counted_two_for_acceleration_only=[o["member"] for o in out if o["count_basis"] == "acceleration only"],
            members_not_in_gaia_source=[o["member"] for o in out if not o["in_gaia_source"]],
            members_unreliable=[o["member"] for o in out if o["unreliable_astrometry"] == "true"],
            members_without_ruwe_by_origin=dict(Counter(o["astrometry_origin"] for o in out if not o["ruwe"])),
            members_ruwe_gt_1p4=sum(1 for o in out if o["ruwe"] and float(o["ruwe"]) > 1.4))
json.dump(summ, open(os.path.join(OUT, "s9_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1))
