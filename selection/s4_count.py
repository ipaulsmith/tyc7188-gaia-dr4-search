"""Step 4b. How many stars ("bodies") does each group count?

Question: how many stars are there in each candidate system, from the Gaia DR4
records of its members?

Counting rule, bodies(source, mode):
  two orbits of the three wanted types = 3 bodies; otherwise any orbit, an eclipsing
  binary or an acceleration solution = 2 bodies; otherwise 1; plus 1 for every
  nss_resolved_pair partner that is not in the member list of the group.
Modes:
  "old"      one group per central star (a star can be in two groups);
  "dedup"    groups joined through shared stars (connected components), each counted once;
  "noacc"    dedup + an acceleration solution alone adds no body;
  "strict"   dedup + noacc + a central star whose only solutions are OrbitalAlternativeMultiple
             outside strict_sample: the second orbit is not counted (3 -> 2 bodies).
The paper uses the main rule variant with mode "dedup".

Inputs: out/t3_bound_<variant>.csv, out/t4_info.json.
Outputs: out/t4_systems_<variant>_<mode>.csv (8 files; elbadry/dedup has the 244 systems),
out/s4_summary.json.
Run: python s4_count.py   (from selection/)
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
            why.append("second orbit outside strict_sample"); m = []
            n, w2 = 2, "2 bodies: OrbitalAlternativeMultiple (one orbit)"
            why.append(w2)
            return n, why, [(r["source_id_secondary"], r["solution_type"], r["separation"]) for r in i.get("rp", [])]
    n = 1
    if m:
        n = 3; why.append("3 bodies: " + "/".join(sorted({r["solution_type"] for r in m})))
    else:
        t = i.get("two", []) + [r for r in i.get("multi", []) if r["solution_type"] not in TRI]
        if t:
            n = 2; why.append("2 bodies: " + "/".join(sorted({r["solution_type"] for r in t})))
        elif i.get("ecl"):
            n = 2; why.append("2 bodies: eclipsing binary")
        elif i.get("acc"):
            if mode in ("noacc", "strict"):
                why.append("acceleration not counted")
            else:
                n = 2; why.append("2 bodies: acceleration only " + i["acc"][0]["solution_type"])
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
    else:  # connected components over all accepted pairs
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
            if any("acceleration only" in w for w in why):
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
