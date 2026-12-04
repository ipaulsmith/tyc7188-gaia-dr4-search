"""Step 6. What fraction of real bound companions does the pair rule find?

Question: if a bound companion on a random orbit is placed next to every central star,
how often does the rule accept it?

Injection test of PREREG.md: 20 artificial companions per central star, semi-major axis
50 to 15 000 au (uniform in the logarithm), eccentricity 0 to 0.9, total mass 1 to 3.5
solar masses, random orientation and phase; companions that fall beyond 10 000 au on the
sky are dropped; errors typical for the magnitude of the companion are added.
No network needed.

Inputs: out/t1_primaries.csv, out/t2_cone_sources.csv (for the median errors by magnitude).
Outputs: out/t6_inject.csv, out/s6_summary.json.
Run: python s6_inject.py   (from selection/)
"""
import csv, json, math, os
import numpy as np
from gtap import OUT
from crit import check

rng = np.random.default_rng(20261204)
P = list(csv.DictReader(open(os.path.join(OUT, "t1_primaries.csv"))))

# median errors by magnitude (stars in the cones of step 2 that have a parallax)
G, EP, ER, ED = [], [], [], []
for r in csv.DictReader(open(os.path.join(OUT, "t2_cone_sources.csv"))):
    if r["b_parallax_error"] and r["b_pmra_error"] and r["b_phot_g_mean_mag"]:
        G.append(float(r["b_phot_g_mean_mag"])); EP.append(float(r["b_parallax_error"]))
        ER.append(float(r["b_pmra_error"])); ED.append(float(r["b_pmdec_error"]))
G, EP, ER, ED = map(np.array, (G, EP, ER, ED))
bins = np.arange(3, 21.5, 0.5)
med = {}
for lo in bins:
    m = (G >= lo) & (G < lo + 0.5)
    if m.sum() >= 5:
        med[round(lo, 1)] = (np.median(EP[m]), np.median(ER[m]), np.median(ED[m]))
keys = np.array(sorted(med))


def errs(g):
    k = keys[np.argmin(np.abs(keys - (math.floor(g * 2) / 2)))]
    return med[k]


def kepler(M, e):
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


NPER = 20
rows = []
for p in P:
    plx = float(p["parallax"]); ga = float(p["phot_g_mean_mag"]) if p["phot_g_mean_mag"] else 12.0
    n = NPER
    a_au = 10 ** rng.uniform(math.log10(50), math.log10(15000), n)
    e = rng.uniform(0, 0.9, n); Mt = rng.uniform(1.0, 3.5, n)
    E = kepler(rng.uniform(0, 2 * np.pi, n), e)
    x = a_au * (np.cos(E) - e); y = a_au * np.sqrt(1 - e ** 2) * np.sin(E)
    rr = a_au * (1 - e * np.cos(E))
    n_mean = 2 * np.pi * np.sqrt(Mt / a_au ** 3)          # rad/yr
    vx = -a_au * n_mean * np.sin(E) / (1 - e * np.cos(E))   # au/yr
    vy = a_au * n_mean * np.sqrt(1 - e ** 2) * np.cos(E) / (1 - e * np.cos(E))
    inc = np.arccos(rng.uniform(-1, 1, n)); om = rng.uniform(0, 2 * np.pi, n); Om = rng.uniform(0, 2 * np.pi, n)
    for j in range(n):
        co, so, cO, sO, ci, si = math.cos(om[j]), math.sin(om[j]), math.cos(Om[j]), math.sin(Om[j]), math.cos(inc[j]), math.sin(inc[j])
        R = np.array([[cO * co - sO * so * ci, -cO * so - sO * co * ci],
                      [sO * co + cO * so * ci, -sO * so + cO * co * ci]])  # projection on the sky (X = north, Y = east)
        X, Y = R @ np.array([x[j], y[j]]); VX, VY = R @ np.array([vx[j], vy[j]])
        s_au = math.hypot(X, Y); theta = s_au * plx / 1000
        if s_au > 10000:
            continue
        gb = min(20.5, ga + rng.uniform(0, 6)); eb_p, eb_r, eb_d = errs(gb)
        ea_p, ea_r, ea_d = float(p["parallax_error"]), float(p["pmra_error"]), float(p["pmdec_error"])
        dmu_de, dmu_ra = VX * plx, VY * plx                  # mas/yr
        b = dict(parallax=plx + rng.normal(0, eb_p) - rng.normal(0, ea_p), parallax_error=eb_p,
                 pmra=float(p["pmra"]) + dmu_ra + rng.normal(0, eb_r) - rng.normal(0, ea_r), pmra_error=eb_r,
                 pmdec=float(p["pmdec"]) + dmu_de + rng.normal(0, eb_d) - rng.normal(0, ea_d), pmdec_error=eb_d,
                 phot_g_mean_mag=gb)
        okp, whyp, _, _ = check(p, b, theta, "plan")
        oke, whye, _, _ = check(p, b, theta, "elbadry")
        rows.append(dict(a_id=p["source_id"], plx=plx, a_au=round(a_au[j], 1), e=round(e[j], 3), M=round(Mt[j], 2),
                         sep_au=round(s_au, 1), sep_arcsec=round(theta, 3), dG=round(gb - ga, 2), G_b=round(gb, 2),
                         v_tan_kms=round(math.hypot(VX, VY) * 4.74, 3), plan_ok=int(okp), plan_why=whyp,
                         elbadry_ok=int(oke), elbadry_why=whye))
with open(os.path.join(OUT, "t6_inject.csv"), "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

def frac(sel, key="plan_ok"):
    s = [r for r in rows if sel(r)]
    return dict(n=len(s), found=sum(r[key] for r in s), frac=round(sum(r[key] for r in s) / len(s), 4) if s else None)

from collections import Counter
summ = dict(
    injected=len(rows),
    plan=frac(lambda r: True), elbadry=frac(lambda r: True, "elbadry_ok"),
    plan_reject_reasons=dict(Counter(r["plan_why"] for r in rows if not r["plan_ok"])),
    by_sep_au={f"{lo}-{hi}": frac(lambda r, lo=lo, hi=hi: lo <= r["sep_au"] < hi)
               for lo, hi in ((0, 100), (100, 1000), (1000, 3000), (3000, 6450), (6450, 10001))},
    by_dG={f"{lo}-{lo + 2}": frac(lambda r, lo=lo: lo <= r["dG"] < lo + 2) for lo in (0, 2, 4)},
    by_plx={f"{lo}-{hi}": frac(lambda r, lo=lo, hi=hi: lo <= r["plx"] < hi) for lo, hi in ((1, 3), (3, 10), (10, 100))},
    like_tyc_C=frac(lambda r: 10 <= r["plx"] < 30 and 3000 <= r["sep_au"] < 10001 and r["dG"] < 4),
    theta_ge_1arcsec=frac(lambda r: r["sep_arcsec"] >= 1),
)
json.dump(summ, open(os.path.join(OUT, "s6_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps(summ, ensure_ascii=False, indent=1))
