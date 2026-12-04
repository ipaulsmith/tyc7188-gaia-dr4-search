"""Сравнение Gaia DR2, DR3, DR4 по A, B, C, D из сохранённых ответов raw/gaia_*.csv.
Пишет compare_dr.md (таблицы) и печатает. Сети не трогает. Запуск из novelty/."""
import csv, math, os
def rd(f): return list(csv.DictReader(open(f))) if os.path.exists(f) else []
by = lambda rows, k="source_id": {r[k]: r for r in rows}
DR4 = dict(A="5448465052078103040", B="5448465052078627584", C="5448465189517583360", D="5448465189517583232")
DR3 = dict(A="5448465052078103040", B="5448465052074161664", C="5448465189517057024", D=None)
DR2 = dict(A="5448465052074161792", B="5448465052074161664", C="5448465189516230016", D=None)
g4 = by(rd("raw/gaia_dr4_gaia_source.csv")); g3 = by(rd("raw/gaia_dr3_gaia_source.csv")); g2 = by(rd("raw/gaia_dr2_gaia_source.csv"))
f = lambda x, n=3: "" if x in (None, "") else f"{float(x):.{n}f}"
out = ["| Звезда | Выпуск | Номер | Параллакс, мсд | μα*, мсд/год | μδ, мсд/год | RUWE | Чем решена астрометрия | Флаги двойственности |", "|---|---|---|---|---|---|---|---|---|"]
for s in "ABCD":
    for rel, ids, tab in (("DR2", DR2, g2), ("DR3", DR3, g3), ("DR4", DR4, g4)):
        sid = ids[s]
        if not sid: out.append(f"| {s} | {rel} | нет | | | | | источника нет | |"); continue
        r = tab.get(sid)
        if not r: out.append(f"| {s} | {rel} | {sid} | нет строки | | | | | |"); continue
        if rel == "DR3":
            flags = f"non_single_star={r['non_single_star']}; ipd_frac_multi_peak={r['ipd_frac_multi_peak']} %; duplicated_source={r['duplicated_source']}; RV {f(r['radial_velocity'],2)}±{f(r['radial_velocity_error'],2)}, p(χ²)={r['rv_chisq_pvalue']}" if r.get("non_single_star") is not None else ""
            orig = "одиночная звезда, " + {"31": "5 параметров", "95": "6 параметров"}.get(r['astrometric_params_solved'], r['astrometric_params_solved'])
        elif rel == "DR4":
            flags = f"ipd_frac_multi_peak={r.get('ipd_frac_multi_peak','')} %; RV {f(r.get('radial_velocity'),2)}±{f(r.get('radial_velocity_error'),2)} ({r.get('radial_velocity_origin','')})"
            orig = r.get("astrometry_origin", "")
        else:
            flags = ""; orig = "одиночная звезда"
        out.append(f"| {s} | {rel} | {sid} | {f(r['parallax'])} ± {f(r['parallax_error'])} | {f(r['pmra'])} | {f(r['pmdec'])} | {f(r.get('ruwe'),2)} | {orig} | {flags} |")
def diff(rel, tab, ids, a="A", c="C"):
    ra, rc = tab.get(ids[a]), tab.get(ids[c])
    if not ra or not rc: return None
    d = float(ra["parallax"]) - float(rc["parallax"]); e = math.hypot(float(ra["parallax_error"]), float(rc["parallax_error"]))
    return d, e, d / e
out += ["", "Разница параллаксов A минус C (ошибки сложены без учёта корреляций):", ""]
for rel, tab, ids in (("DR2", g2, DR2), ("DR3", g3, DR3), ("DR4", g4, DR4)):
    x = diff(rel, tab, ids)
    if x: out.append(f"- {rel}: {x[0]:+.3f} ± {x[1]:.3f} мсд, это {x[2]:+.1f} σ")
out += ["", "Сдвиг собственного движения DR4 минус DR3 (мсд/год), в единицах ошибки DR3:", ""]
for s in "ABC":
    r3, r4 = g3.get(DR3[s]), g4.get(DR4[s])
    if r3 and r4:
        da = float(r4["pmra"]) - float(r3["pmra"]); dd = float(r4["pmdec"]) - float(r3["pmdec"])
        out.append(f"- {s}: Δμα* {da:+.2f} ({da/float(r3['pmra_error']):+.1f} σ), Δμδ {dd:+.2f} ({dd/float(r3['pmdec_error']):+.1f} σ)")
# альтернативные решения DR4 (all_source_astrometry), если запрос уже прошёл
alt = rd("raw/gaia_dr4_all_source_astrometry.csv")
if alt:
    aa = {r["source_id"]: r for r in alt}
    ra, rc = aa.get(DR4["A"]), aa.get(DR4["C"])
    if ra and rc:
        d = float(ra["parallax"]) - float(rc["parallax"]); e = math.hypot(float(ra["parallax_error"]), float(rc["parallax_error"]))
        out += ["", f"- DR4, одиночные решения из all_source_astrometry (без орбит): {d:+.3f} ± {e:.3f} мсд, это {d/e:+.1f} σ"]
    out += ["", "Все решения DR4 для этих номеров (`all_source_astrometry`):", "", "| Номер | solution_id | Параллакс | μα* | μδ | RUWE | astrometric_params | source_ids_sharing_transits |", "|---|---|---|---|---|---|---|---|"]
    for r in alt:
        out.append(f"| {r['source_id']} | {r.get('solution_id','')} | {f(r.get('parallax'))} ± {f(r.get('parallax_error'))} | {f(r.get('pmra'))} | {f(r.get('pmdec'))} | {f(r.get('ruwe'),2)} | {r.get('astrometric_params','')} | {r.get('source_ids_sharing_transits','')} |")
rp = rd("raw/gaia_dr4_nss_resolved_pair.csv")
if rp:
    out += ["", "Пара в `nss_resolved_pair` DR4:", ""]
    for r in rp:
        keys = [k for k in r if any(t in k for t in ("source_id", "parallax", "pmra", "pmdec", "solution_type", "separation", "sep"))]
        out.append("- " + "; ".join(f"{k}={r[k]}" for k in keys if r[k] != ""))
open("compare_dr.md", "w").write("\n".join(out) + "\n"); print("\n".join(out))
