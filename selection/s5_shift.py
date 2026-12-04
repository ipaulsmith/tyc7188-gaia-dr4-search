"""Step 5b. How many companions does chance alone give?

Question: if every central star is moved to 16 other places on the sky, how many
"companions" does the same pair rule find there, where no real companion can be?

Inputs: out/t1_primaries.csv, out/t5_cones.csv, out/s5_fields_summary.json,
out/t3_bound_<main>.csv, out/t4_systems_<main>_dedup.csv; Gaia archive (or raw/) for
the multiplicity tables of the chance companions.
Steps: (1) check on known pairs: without a shift the fields give back the pairs of step 3;
(2) the 16 shifts of PREREG.md; (3) count the bodies of the chance companions with the
rule of step 4; (4) repeat at the real places with other radii, other proper-motion
thresholds and the other variant of the rule.
Outputs: out/t5_chance.csv, out/s5_summary.json.
Run: python s5_shift.py   (from selection/)
"""
import csv, json, math, os
from collections import Counter, defaultdict
from gtap import OUT, tap_many
from crit import check, MAIN
from s2_neighbours import angsep
from s5_fields import SHIFTS, shifted
import s4_count as S4

TYC = "5448465052078103040"
AU_TIGHT = 6500.0   # C at 6453 au and D at 6466 au from A: the threshold covers the whole system
P = {p["source_id"]: p for p in csv.DictReader(open(os.path.join(OUT, "t1_primaries.csv")))}
F = defaultdict(dict)   # stars from the 17 cones of every central star (step 5a), without repeats
CONE = defaultdict(lambda: defaultdict(int))  # number of look-alike stars by cone: 0 = the real place
for r in csv.DictReader(open(os.path.join(OUT, "t5_cones.csv"))):
    F[r["a_id"]][r["b_source_id"]] = {k[2:]: v for k, v in r.items() if k.startswith("b_")}
    CONE[r["a_id"]][(int(r["cone"]), r["b_source_id"])] = 1
F = {k: list(v.values()) for k, v in F.items()}
fsum = json.load(open(os.path.join(OUT, "s5_fields_summary.json")))

# real members of the groups (dedup, main variant): left out of the chance companions
members = {}
for r in csv.DictReader(open(os.path.join(OUT, f"t4_systems_{MAIN}_dedup.csv"))):
    mem = set(r["member_ids"].split())
    for s in mem:
        members[s] = mem
real_bodies = {}  # bodies of the real group of the central star
for r in csv.DictReader(open(os.path.join(OUT, f"t4_systems_{MAIN}_dedup.csv"))):
    for x in r["member_ids"].split():
        real_bodies[x] = int(r["n_bodies"])

def search(pid, ra, dec, variant=MAIN, radius_au=10000.0, pmcoef=1.0, exclude=True):
    """companions of the central star pid around the point (ra, dec) among the stars of its field"""
    a = P[pid]; plx = float(a["parallax"]); rmax = radius_au * plx / 1000.0
    out = []
    for b in F.get(pid, []):
        if b["source_id"] == pid or (exclude and b["source_id"] in members.get(pid, ())):
            continue
        s = angsep(ra, dec, float(b["ra"]), float(b["dec"]))
        if s > rmax:
            continue
        ok, why, dmu, lim = check(a, b, s, variant, pmcoef)
        if ok:
            out.append((b, s))
    return out


summ = {"fields": {k: v for k, v in fsum.items() if k != "errors"}}

# 1) check on known pairs: without a shift the fields give the pairs of step 3 (beyond 0.5″)
real = {(r["a_id"], r["b_id"]) for r in csv.DictReader(open(os.path.join(OUT, f"t3_bound_{MAIN}.csv")))}
got0 = set()
for pid, a in P.items():
    for b, s in search(pid, float(a["ra"]), float(a["dec"]), exclude=False):
        got0.add((pid, b["source_id"]))
sep_of = {(r["a_id"], r["b_id"]): float(r["sep_arcsec"]) for r in csv.DictReader(open(os.path.join(OUT, f"t3_bound_{MAIN}.csv")))}
missing = sorted(k for k in real - got0)
summ["known_pairs_check"] = dict(real_pairs=len(real), recovered_from_fields=len(real & got0),
                                 missing=[(k, sep_of[k]) for k in missing], extra=sorted(got0 - real),
                                 missing_all_closer_than_0p5=all(sep_of[k] < 0.5 for k in missing))

# 2) shifts
chance = []  # (shift_index, pid, star, sep, sep_au)
dens_shift = Counter(); dens_home = 0.0
for k, (rho, pa) in enumerate(SHIFTS):
    for pid, a in P.items():
        ra, de = shifted(float(a["ra"]), float(a["dec"]), rho, pa)
        for b, s in search(pid, ra, de):
            assert b["source_id"] not in members.get(pid, ()), "a real member of the group at a shifted place"
            chance.append(dict(shift=k, rho=rho, pa=pa, a_id=pid, b_id=b["source_id"], sep=round(s, 3),
                               sep_au=round(s * 1000 / float(a["parallax"]), 1), b_G=b["phot_g_mean_mag"]))

# density of look-alike stars (passed the filter on the server): the real place without group members against the shifts
home = sum(1 for pid in P for (k, sid) in CONE[pid] if k == 0 and sid != pid and sid not in members.get(pid, ()))
away = sum(1 for pid in P for (k, sid) in CONE[pid] if k > 0) / len(SHIFTS)
summ["density_lookalikes"] = dict(home_without_members=home, shifted_mean_per_shift=away,
                                  ratio_home_to_shifted=round(home / away, 3) if away else None,
                                  note="sums over all 2077 central stars, cones of 12 500 au")

# 3) bodies of the chance companions (same tables and rule as step 4)
ids = sorted({c["b_id"] for c in chance})
Q = {k: v for k, v in {
    "two": "SELECT source_id, solution_type, period, significance, flags FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({})",
    "multi": "SELECT source_id, solution_type, period, period2, significance, flags FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({})",
    "acc": "SELECT source_id, solution_type FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({})",
    "ecl": "SELECT source_id, frequency, derived_primary_ecl_depth, global_ranking FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({})",
    "rp": "SELECT source_id, source_id_secondary, solution_type, separation FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({})",
}.items()}
jobs, keys = [], []
for key, tmpl in Q.items():
    for i in range(0, len(ids), 100):
        jobs.append((tmpl.format(",".join(ids[i:i + 100])), "s5_nss_" + key, dict(expect_cols=["source_id"]))); keys.append(key)
cinfo = {i: {} for i in ids}
for key, r in zip(keys, tap_many(jobs) if jobs else []):
    if isinstance(r, Exception):
        raise r
    for row in r:
        cinfo[row["source_id"]].setdefault(key, []).append(row)
S4.info = cinfo
for c in chance:
    n, why, rp = S4.bodies(c["b_id"], "dedup")
    c["b_bodies"] = n + len(rp); c["b_why"] = ";".join(why)
with open(os.path.join(OUT, "t5_chance.csv"), "w") as f:
    if chance:
        w = csv.DictWriter(f, fieldnames=list(chance[0].keys())); w.writeheader(); w.writerows(chance)

K = len(SHIFTS); N = len(P)
per_shift = []
for k in range(K):
    cs = [c for c in chance if c["shift"] == k]
    tight = defaultdict(int); all10 = defaultdict(int); any10 = set()
    for c in cs:
        any10.add(c["a_id"]); all10[c["a_id"]] += c["b_bodies"]
        if c["sep_au"] <= AU_TIGHT:
            tight[c["a_id"]] += c["b_bodies"]
    per_shift.append(dict(shift=SHIFTS[k], companions_10000au=len(cs),
                          companions_tight=sum(1 for c in cs if c["sep_au"] <= AU_TIGHT),
                          primaries_with_any=len(any10),
                          primaries_tight_ge1_body=sum(1 for v in tight.values() if v >= 1),
                          primaries_tight_ge3_bodies=sum(1 for v in tight.values() if v >= 3),
                          primaries_ge3_bodies_10000au=sum(1 for v in all10.values() if v >= 3),
                          fake_ge7_total=sum(1 for p, v in tight.items() if real_bodies.get(p, 3) + v >= 7)))
mean = lambda key: sum(s[key] for s in per_shift) / K
summ["shifts"] = per_shift
summ["R1_per_primary_per_direction_10000au"] = mean("companions_10000au") / N
summ["R1_per_primary_per_direction_tight"] = mean("companions_tight") / N
summ["R2_fraction_repeats_tight_ge3_bodies"] = sum(1 for s in per_shift if s["primaries_tight_ge3_bodies"] > 0) / K
summ["R2b_fraction_repeats_tight_ge1_body"] = sum(1 for s in per_shift if s["primaries_tight_ge1_body"] > 0) / K
summ["expected_false_ge3_tight_per_search"] = mean("primaries_tight_ge3_bodies")
summ["expected_false_ge1_tight_per_search"] = mean("primaries_tight_ge1_body")
summ["expected_false_ge3_bodies_10000au_per_search"] = mean("primaries_ge3_bodies_10000au")
summ["main_variant"] = MAIN; summ["AU_TIGHT"] = AU_TIGHT
summ["expected_false_companions_10000au_per_search"] = mean("companions_10000au")
summ["expected_primaries_with_false_companion_per_search"] = mean("primaries_with_any")
summ["upper95_if_zero_independent"] = 3.0 / K
# model estimate: rate of chance bodies within 6450 au per star × fraction of chance companions with >=2 bodies
tc = [c for c in chance if c["sep_au"] <= AU_TIGHT]
lam = len(tc) / (K * N)
frac_multi = {m: (sum(1 for c in chance if c["b_bodies"] >= m) / len(chance) if chance else 0) for m in (2, 3)}
summ["model"] = dict(lambda_tight_per_primary=lam, fraction_chance_with_ge2_bodies=frac_multi[2],
                     fraction_chance_with_ge3_bodies=frac_multi[3],
                     expected_ge3_from_one_triple_companion=N * lam * frac_multi[3],
                     expected_ge3_from_pair_plus_single=N * (lam * frac_multi[2]) * lam,
                     note="≥3 bodies within 6450 au: either one chance companion that is itself ≥3 bodies, or a double one plus one more")

# 4) variants of the rule at the real places: radius ±25 %, proper-motion threshold ±20 %, the other variant of the rule
var = {}
for name, kw in (("base", {}), ("radius_7500", dict(radius_au=7500)), ("radius_12500", dict(radius_au=12500)),
                 ("pm_x0.8", dict(pmcoef=0.8)), ("pm_x1.2", dict(pmcoef=1.2)), ("old_rule_plan", dict(variant="plan"))):
    pairs = set()
    for pid, a in P.items():
        for b, s in search(pid, float(a["ra"]), float(a["dec"]), exclude=False, **kw):
            pairs.add((pid, b["source_id"]))
    # pairs closer than 0.5″ may not pass the field filter: join them (a set, no double count) with the pairs of step 3
    close = {(r["a_id"], r["b_id"]) for r in csv.DictReader(open(os.path.join(OUT, f"t3_bound_{kw.get('variant', MAIN)}.csv")))
             if float(r["sep_arcsec"]) < 0.5}
    pairs |= close
    pr = {}
    for pid, _ in pairs:
        pr[pid] = pr.get(pid, 0) + 1
    sh = []
    for k, (rho, pa) in enumerate(SHIFTS):
        n = 0
        for pid, a in P.items():
            ra, de = shifted(float(a["ra"]), float(a["dec"]), rho, pa)
            n += len(search(pid, ra, de, **kw))
        sh.append(n)
    var[name] = dict(primaries_with_companion=len(pr), pairs=sum(pr.values()),
                     tyc_companions=pr.get(TYC, 0), false_pairs_per_search=sum(sh) / K)
summ["variants_real_positions"] = var
json.dump(summ, open(os.path.join(OUT, "s5_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in summ.items() if k != "shifts"}, ensure_ascii=False, indent=1))
for s in per_shift:
    print(s)
