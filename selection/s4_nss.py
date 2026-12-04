"""Шаг 4а. Двойственность всех звёзд в найденных группах по таблицам Gaia DR4
(как старый step_c.py) + флаг strict_sample для решений OrbitalAlternativeMultiple
и пары nss_resolved_pair, где звезда стоит второй (старый скрипт их не смотрел)."""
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
print("звёзд", len(ids), {k: sum(1 for v in info.values() if k in v) for k in Q})
