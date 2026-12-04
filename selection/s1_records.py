"""Шаг 1. Записи Gaia DR4 с двумя орбитами трёх типов -> главные звёзды поиска.

Правило (план, стр. 2): типы OrbitalAlternativeMultiple, SB1SB1, SB2SB1 из
gaiadr4.nss_multiple_orbits; одна строка на источник; нужен параллакс > 1 мсд
(расстояние меньше 1 кпк), иначе 10 000 а.е. меньше 10 угл. сек.
"""
import csv, json, os
from collections import Counter
from gtap import tap, tap_many, fnum, OUT

TYPES = ("OrbitalAlternativeMultiple", "SB1SB1", "SB2SB1")
T = ",".join(f"'{t}'" for t in TYPES)
COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        "phot_g_mean_mag, bp_rp, ruwe, radial_velocity, radial_velocity_error")

# 1а. контрольный счёт на стороне архива
cnt = tap(f"SELECT solution_type, COUNT(*) AS n, COUNT(DISTINCT source_id) AS nu "
          f"FROM gaiadr4.nss_multiple_orbits WHERE solution_type IN ({T}) GROUP BY solution_type", "s1_count")
n_arch = sum(int(r["n"]) for r in cnt)

# 1б. все записи этих типов (без JOIN, чтобы ничего не потерять)
rec = tap(f"SELECT source_id, solution_type, period, period2, significance, flags "
          f"FROM gaiadr4.nss_multiple_orbits WHERE solution_type IN ({T})", "s1_records",
          expect_cols=["source_id", "solution_type"])
assert len(rec) == n_arch, (len(rec), n_arch)

# 1в. астрометрия этих источников из gaia_source
ids = sorted({r["source_id"] for r in rec})
src = {}
jobs = [(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids[k:k+100])})",
         "s1_source", dict(expect_cols=["source_id", "parallax"])) for k in range(0, len(ids), 100)]
for res in tap_many(jobs):
    if isinstance(res, Exception):
        raise res
    for r in res:
        src[r["source_id"]] = r

# разбивка
by_src = {}
for r in rec:
    by_src.setdefault(r["source_id"], []).append(r)
dups = {s: v for s, v in by_src.items() if len(v) > 1}
fate = {}
for s in ids:
    g = src.get(s)
    if g is None:
        fate[s] = "нет строки в gaia_source"
    elif fnum(g["parallax"]) is None:
        fate[s] = "нет параллакса"
    elif fnum(g["parallax"]) <= 1.0:
        fate[s] = "параллакс <= 1 мсд"
    else:
        fate[s] = "главная звезда поиска"

with open(os.path.join(OUT, "t1_records.csv"), "w") as f:
    w = csv.writer(f)
    w.writerow(["source_id", "solution_type", "period", "period2", "significance", "flags", "n_records", "fate"])
    for r in sorted(rec, key=lambda r: (r["source_id"], r["solution_type"])):
        w.writerow([r[k] for k in ("source_id", "solution_type", "period", "period2", "significance", "flags")]
                   + [len(by_src[r["source_id"]]), fate[r["source_id"]]])

prim = [dict(src[s], types="/".join(sorted(x["solution_type"] for x in by_src[s])))
        for s in ids if fate[s] == "главная звезда поиска"]
with open(os.path.join(OUT, "t1_primaries.csv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=list(prim[0].keys()))
    w.writeheader(); w.writerows(prim)

summary = dict(
    records_archive_count=n_arch,
    records_by_type={r["solution_type"]: int(r["n"]) for r in cnt},
    records_fetched=len(rec),
    unique_sources=len(ids),
    sources_with_2_records=len(dups),
    dup_type_pairs=dict(Counter("+".join(sorted(x["solution_type"] for x in v)) for v in dups.values())),
    fate=dict(Counter(fate.values())),
    primaries=len(prim),
)
summary["check_sum"] = sum(summary["fate"].values()) == len(ids)
json.dump(summary, open(os.path.join(OUT, "s1_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps(summary, ensure_ascii=False, indent=1))
