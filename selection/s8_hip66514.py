"""Step 8. A known test case: HIP 66514.

Question: what does the counting rule give for HIP 66514, which the Multiple Star
Catalog of Tokovinin lists as a system of five stars? (The first version of the count
gave six.)

Inputs: Gaia archive (or raw/): its rows in nss_multiple_orbits and in the validation
table of OrbitalAlternative solutions; out/t4_systems_*.csv.
Outputs: out/s8_summary.json (the count in every variant and mode).
Run: python s8_hip66514.py   (from selection/)
"""
import csv, json, os
from gtap import tap, OUT

HIP = "1475763102349388032"
multi = tap(f"SELECT source_id, solution_type, period, period2, significance, flags FROM gaiadr4.nss_multiple_orbits "
            f"WHERE source_id={HIP}", "s8_multi")
crit = tap(f"SELECT * FROM gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0 WHERE source_id={HIP}", "s8_k2a0")
keep = ("source_id", "strict_sample")
summ = dict(gaia_id=HIP, multi=multi, k2_a0={k: v for k, v in (crit[0].items() if crit else []) if k in keep or k.startswith("dbic")})
for variant in ("plan", "elbadry"):
    for mode in ("old", "dedup", "noacc", "strict"):
        for r in csv.DictReader(open(os.path.join(OUT, f"t4_systems_{variant}_{mode}.csv"))):
            if HIP in r["member_ids"].split():
                summ[f"{variant}/{mode}"] = dict(n_bodies=int(r["n_bodies"]), members=r["members"], rp_extra=r["rp_extra"])
json.dump(summ, open(os.path.join(OUT, "s8_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1))
