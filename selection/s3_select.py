"""Шаг 3. Отбор попутчиков в кругах 10 000 а.е., два варианта правил (crit.py),
проверка «с обеих сторон» и разбивка всех главных звёзд."""
import csv, json, os
from collections import Counter
from gtap import OUT
from crit import check

P = {p["source_id"]: p for p in csv.DictReader(open(os.path.join(OUT, "t1_primaries.csv")))}
S2 = json.load(open(os.path.join(OUT, "s2_summary.json")))
pairs = list(csv.DictReader(open(os.path.join(OUT, "t2_cone_sources.csv"))))
STAGES = ["у соседа нет параллакса или движения", "качество параллакса соседа", "качество параллакса (обе звезды)",
          "параллакс не совпадает", "движение не совпадает", ""]

out, summ = [], {}
by_a = {}
for p in pairs:
    a = P[p["a_id"]]
    b = {k[2:]: v for k, v in p.items() if k.startswith("b_")}
    sep = float(p["sep"])
    row = dict(a_id=p["a_id"], b_id=b["source_id"], sep_arcsec=round(sep, 4),
               sep_au=round(sep * 1000 / float(a["parallax"]), 1), b_G=b["phot_g_mean_mag"])
    for v in ("plan", "elbadry"):
        ok, why, dmu, lim = check(a, b, sep, v)
        # обратная сторона: сосед как главная звезда, главная как сосед
        ok_r, why_r, _, _ = check(b, a, sep, v) if b["parallax"] not in ("", None) else (False, "нет параллакса", 0, 0)
        row.update({f"{v}_ok": int(ok), f"{v}_why": why, f"{v}_dmu": "" if dmu is None else round(dmu, 4),
                    f"{v}_lim": "" if lim is None else round(lim, 4), f"{v}_reverse_ok": int(ok_r)})
    out.append(row)
    by_a.setdefault(p["a_id"], []).append(row)

with open(os.path.join(OUT, "t3_pairs_all.csv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

for v in ("plan", "elbadry"):
    acc = [r for r in out if r[f"{v}_ok"]]
    with open(os.path.join(OUT, f"t3_bound_{v}.csv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(acc)
    fate = {}
    for pid in P:
        if pid in S2["errors"]:
            fate[pid] = "ошибка запроса"; continue
        rs = by_a.get(pid, [])
        if not rs:
            fate[pid] = "в круге нет других источников"; continue
        if any(r[f"{v}_ok"] for r in rs):
            fate[pid] = "есть попутчик"; continue
        best = max(STAGES.index(r[f"{v}_why"]) for r in rs)
        fate[pid] = "все соседи отброшены; дальше всех дошёл до: " + STAGES[best]
    summ[v] = dict(
        primaries=len(P), fate=dict(sorted(Counter(fate.values()).items())),
        fate_sum_ok=sum(Counter(fate.values()).values()) == len(P),
        pairs_considered=len(out),
        pairs_reject_reason=dict(Counter(r[f"{v}_why"] or "прошла" for r in out)),
        bound_pairs=len(acc), primaries_with_companion=len({r["a_id"] for r in acc}),
        companions_per_primary=dict(sorted(Counter(Counter(r["a_id"] for r in acc).values()).items())),
        bound_pairs_reverse_fails=sum(1 for r in acc if not r[f"{v}_reverse_ok"]),
        bound_pairs_both_primaries=sum(1 for r in acc if r["b_id"] in P),
    )
    json.dump(fate, open(os.path.join(OUT, f"t3_fate_{v}.json"), "w"), ensure_ascii=False, indent=0)

plan_set = {(r["a_id"], r["b_id"]) for r in out if r["plan_ok"]}
eb_set = {(r["a_id"], r["b_id"]) for r in out if r["elbadry_ok"]}
summ["compare"] = dict(both=len(plan_set & eb_set), only_plan=sorted(plan_set - eb_set), only_elbadry=sorted(eb_set - plan_set))
json.dump(summ, open(os.path.join(OUT, "s3_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1))
