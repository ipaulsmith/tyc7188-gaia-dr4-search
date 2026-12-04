"""Step 4a. What does Gaia DR4 know about the multiplicity of every star in the groups?

Question: which of the stars of the accepted pairs have an orbit, an acceleration
solution, an eclipsing-binary record or a resolved-pair record in Gaia DR4?

Inputs: out/t3_bound_plan.csv, out/t3_bound_elbadry.csv; Gaia archive (or raw/).
Steps: seven queries per batch of 100 sources: nss_two_body_orbit, nss_multiple_orbits,
nss_acceleration_astro, vari_eclipsing_binary, nss_resolved_pair (as the first and as the
second star of the pair), and the strict_sample flag of OrbitalAlternativeMultiple solutions.
Outputs: out/t4_info.json (all rows found, by source).
Run: python s4_nss.py   (from selection/)
"""
import csv, json, os
from gtap import tap_many, OUT

ids = set()
for v in ("plan", "elbadry"):
    for r in csv.DictReader(open(os.path.join(OUT, f"t3_bound_{v}.csv"))):
        ids |= {r["a_id"], r["b_id"]}
ids = sorted(ids)
Q = {
    "two": "SELECT source_id, solution_type, period, significance, flags FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({})",
    "multi": "SELECT source_id, solution_type, period, period2, significance, flags FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({})",
    "acc": "SELECT source_id, solution_type FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({})",
    "ecl": "SELECT source_id, frequency, derived_primary_ecl_depth, global_ranking FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({})",
    "rp": "SELECT source_id, source_id_secondary, solution_type, separation FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({})",
    "rp_as_secondary": "SELECT source_id_secondary AS source_id, source_id AS source_id_primary, solution_type, separation FROM gaiadr4.nss_resolved_pair WHERE source_id_secondary IN ({})",
    "strict": "SELECT source_id, strict_sample FROM gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0 WHERE source_id IN ({})",
}
jobs, keys = [], []
for key, tmpl in Q.items():
    for k in range(0, len(ids), 100):
        jobs.append((tmpl.format(",".join(ids[k:k + 100])), "s4_" + key, dict(expect_cols=["source_id"])))
        keys.append(key)
res = tap_many(jobs)
info = {i: {} for i in ids}
for key, r in zip(keys, res):
    if isinstance(r, Exception):
        raise r
    for row in r:
        info[row["source_id"]].setdefault(key, []).append(row)
json.dump(info, open(os.path.join(OUT, "t4_info.json"), "w"), indent=0)
print("stars", len(ids), {k: sum(1 for v in info.values() if k in v) for k in Q})
