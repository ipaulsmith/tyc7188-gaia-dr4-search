"""Шаг 4б. Подсчёт тел в каждой группе.

Правило старого step_d.py (повторено дословно в bodies(..., mode="old")):
  две орбиты трёх нужных типов = 3 тела; иначе любая орбита, затменная или
  ускорение = 2 тела; иначе 1; плюс +1 за каждого партнёра nss_resolved_pair,
  которого нет в списке группы.
Режимы проверки (план, стр. 2, п. 3):
  "old"      как было, группы по каждой главной отдельно (повторы возможны);
  "dedup"    группы склеены по общим звёздам (связные компоненты), каждая один раз;
  "noacc"    dedup + ускорение само по себе тело не добавляет;
  "strict"   dedup + noacc + у главной OrbitalAlternativeMultiple вне strict_sample
             вторая орбита не считается (3 -> 2 тела), если других решений нет.
"""
import csv, json, os, sys
from collections import Counter
from gtap import OUT

TRI = {"OrbitalAlternativeMultiple", "SB1SB1", "SB2SB1"}
TYC = "5448465052078103040"
info = json.load(open(os.path.join(OUT, "t4_info.json")))


def bodies(sid, mode):
    i = info.get(sid, {}); why = []
    m = [r for r in i.get("multi", []) if r["solution_type"] in TRI]
    if mode == "strict" and m:
        strict = {r["source_id"]: r["strict_sample"] for r in i.get("strict", [])}
        if all(r["solution_type"] == "OrbitalAlternativeMultiple" for r in m) and strict.get(sid) != "true":
            why.append("вторая орбита вне strict_sample"); m = []
            n, w2 = 2, "2 тела: OrbitalAlternativeMultiple (одна орбита)"
            why.append(w2)
            return n, why, [(r["source_id_secondary"], r["solution_type"], r["separation"]) for r in i.get("rp", [])]
    n = 1
    if m:
        n = 3; why.append("3 тела: " + "/".join(sorted({r["solution_type"] for r in m})))
    else:
        t = i.get("two", []) + [r for r in i.get("multi", []) if r["solution_type"] not in TRI]
        if t:
            n = 2; why.append("2 тела: " + "/".join(sorted({r["solution_type"] for r in t})))
        elif i.get("ecl"):
            n = 2; why.append("2 тела: затменная")
        elif i.get("acc"):
            if mode in ("noacc", "strict"):
                why.append("ускорение не считаем")
            else:
                n = 2; why.append("2 тела: только ускорение " + i["acc"][0]["solution_type"])
    rp = [(r["source_id_secondary"], r["solution_type"], r["separation"]) for r in i.get("rp", [])]
    return n, why, rp


def systems(variant):
    B = list(csv.DictReader(open(os.path.join(OUT, f"t3_bound_{variant}.csv"))))
    return B


def count(variant, mode):
    B = systems(variant)
    if mode == "old":
        groups = {}
        for p in B:
            groups.setdefault(p["a_id"], {p["a_id"]}).add(p["b_id"])
        groups = [(a, mem) for a, mem in groups.items()]
    else:  # связные компоненты по всем принятым парам
        par = {}
        def find(x):
            par.setdefault(x, x)
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for p in B:
            ra, rb = find(p["a_id"]), find(p["b_id"])
            if ra != rb:
                par[ra] = rb
        comp = {}
        for x in list(par):
            comp.setdefault(find(x), set()).add(x)
        prim = {p["a_id"] for p in B}
        groups = [(sorted(m & prim)[0], m) for m in comp.values()]
    res = []
    for a, mem in groups:
        tot, parts, accs = 0, [], 0
        for s in sorted(mem, key=lambda s: (s != a, s)):
            n, why, _ = bodies(s, mode); tot += n
            parts.append(f"{s}:{n}({';'.join(why)})")
            if any("только ускорение" in w for w in why):
                accs += 1
        extra = sorted({r[0] for s in mem for r in bodies(s, mode)[2] if r[0] not in mem}) if mode != "old" else \
            [r[0] for s in mem for r in bodies(s, mode)[2] if r[0] not in mem]
        tot += len(extra)
        res.append(dict(a_id=a, n_bodies=tot, n_stars_listed=len(mem),
                        member_ids=" ".join(sorted(mem, key=lambda s: (s != a, s))),
                        n_primaries=len(mem & {p["a_id"] for p in B}), acc_only_members=accs,
                        members=" | ".join(parts), rp_extra=" ".join(extra)))
    res.sort(key=lambda r: (-r["n_bodies"], r["a_id"]))
    return res


if __name__ == "__main__":
    summ = {}
    for variant in ("plan", "elbadry"):
        for mode in ("old", "dedup", "noacc", "strict"):
            res = count(variant, mode)
            dist = dict(sorted(Counter(r["n_bodies"] for r in res).items()))
            tyc = [k for k, r in enumerate(res) if TYC in r["member_ids"].split()]
            summ[f"{variant}/{mode}"] = dict(
                groups=len(res), by_bodies=dist, sum_ok=sum(dist.values()) == len(res),
                tyc_bodies=res[tyc[0]]["n_bodies"] if tyc else None,
                tyc_rank=(1 + sum(1 for r in res if r["n_bodies"] > res[tyc[0]]["n_bodies"])) if tyc else None,
                groups_with_two_primaries=sum(1 for r in res if r["n_primaries"] > 1),
                groups_with_acc_only=sum(1 for r in res if r["acc_only_members"]),
                top=[(r["n_bodies"], r["a_id"]) for r in res if r["n_bodies"] >= 6])
            with open(os.path.join(OUT, f"t4_systems_{variant}_{mode}.csv"), "w") as f:
                w = csv.DictWriter(f, fieldnames=list(res[0].keys())); w.writeheader(); w.writerows(res)
    json.dump(summ, open(os.path.join(OUT, "s4_summary.json"), "w"), ensure_ascii=False, indent=1)
    print(json.dumps(summ, ensure_ascii=False, indent=1))
