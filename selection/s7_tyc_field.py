"""Step 7. TYC 7188-1606-1 alone: how likely is a chance companion in its own field?

Question: given the real density of stars in the 5° field around star A, how often
does a star pass the pair rule by chance, and can stars of the Carina-Near moving group
explain the companions?

Inputs: Gaia archive (or the saved answers in raw/): star A and the field of radius 5°
with parallax 10 to 30 mas.
Steps: (1) 2000 random shifts of A inside the ring 0.5° to 4.5°; (2) analytic estimate
from the field stars that would pass the rule at 114″ from A; (3) stars with the same
space velocity as A (Carina-Near).
Outputs: out/t7_carina_near_comoving.csv, out/s7_summary.json.
Run: python s7_tyc_field.py   (from selection/)
Needs numpy < 2: with numpy 2 the text of the field queries changes and the saved
answers are not found (see README).
"""
import csv, json, math, os
import numpy as np
from gtap import tap, OUT
from crit import check, MAIN
from s2_neighbours import angsep

A_ID = "5448465052078103040"
SYSTEM = {"5448465052078103040", "5448465052078627584", "5448465189517583360", "5448465189517583232",
          "5448465052078627456"}  # A, B, C, D and the faint source next to B
R_FIELD = 5.0
AU_TIGHT = 6500.0  # C at 6453 au and D at 6466 au from A
A = tap(f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        f"phot_g_mean_mag, radial_velocity, radial_velocity_error FROM gaiadr4.gaia_source WHERE source_id={A_ID}",
        "s7_A")[0]
ra0, de0, plx0 = float(A["ra"]), float(A["dec"]), float(A["parallax"])
COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        "phot_g_mean_mag, radial_velocity, radial_velocity_error")
# the field is cut into declination strips so that every query fits into 60 s
field = []
edges = np.linspace(de0 - R_FIELD, de0 + R_FIELD, 11)
for lo, hi in zip(edges[:-1], edges[1:]):
    field += tap(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({ra0},{de0},{R_FIELD})) "
                 f"AND dec >= {lo!r} AND dec < {hi!r} AND parallax BETWEEN 10 AND 30 AND parallax_over_error > 5",
                 "s7_field", expect_cols=["source_id"])
field = [r for r in field if r["source_id"] not in SYSTEM and r["pmra"]]
for r in field:
    r["d_deg"] = angsep(ra0, de0, float(r["ra"]), float(r["dec"])) / 3600
summ = dict(field_stars_plx10_30=len(field), A=A)


def shifted(ra, dec, rho, pa):
    r0, d0, t, a = map(math.radians, (ra, dec, rho, pa))
    d1 = math.asin(math.sin(d0) * math.cos(t) + math.cos(d0) * math.sin(t) * math.cos(a))
    r1 = r0 + math.atan2(math.sin(a) * math.sin(t) * math.cos(d0), math.cos(t) - math.sin(d0) * math.sin(d1))
    return math.degrees(r1) % 360, math.degrees(d1)

# 1) 2000 shifts of A in the ring 0.5-4.5°
rng = np.random.default_rng(7188)
NS = 2000
rho = np.sqrt(rng.uniform(0.5 ** 2, 4.5 ** 2, NS)); pa = rng.uniform(0, 360, NS)
cnt114, cnt10k = [], []
for k in range(NS):
    ra, de = shifted(ra0, de0, rho[k], pa[k])
    n1 = n2 = 0
    for b in field:
        if abs(b["d_deg"] - rho[k]) > 0.06:
            continue
        s = angsep(ra, de, float(b["ra"]), float(b["dec"]))
        if s <= 10 * plx0 and check(A, b, s, MAIN)[0]:
            n2 += 1
            if s * 1000 / plx0 <= AU_TIGHT:
                n1 += 1
    cnt114.append(n1); cnt10k.append(n2)
cnt114, cnt10k = np.array(cnt114), np.array(cnt10k)
summ["shifts"] = dict(n=NS, ge1_within_tight=int((cnt114 >= 1).sum()), ge2_within_tight=int((cnt114 >= 2).sum()),
                      ge1_within_10000au=int((cnt10k >= 1).sum()), mean_within_tight=float(cnt114.mean()))

# 2) analytic: field stars that would pass the selection if they stood 114″ from A
th = 6450 * plx0 / 1000
pass114 = [b for b in field if check(A, b, th, MAIN)[0]]
cap = 2 * math.pi * (1 - math.cos(math.radians(R_FIELD))) * (180 / math.pi * 3600) ** 2
summ["analytic"] = dict(stars_passing_at_114arcsec=len(pass114), ids=[b["source_id"] for b in pass114],
                        expected_in_114arcsec=len(pass114) * math.pi * th ** 2 / cap,
                        with_look_elsewhere_2077=2077 * len(pass114) * math.pi * th ** 2 / cap,
                        note="only stars with a proper motion like that of A; for the number over the whole search see s5")

# 3) Carina-Near: stars with the same space velocity as A
def unit(ra, de):
    a, d = math.radians(ra), math.radians(de)
    r = np.array([math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)])
    e = np.array([-math.sin(a), math.cos(a), 0.0])
    n = np.array([-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)])
    return r, e, n
K = 4.740470446
r, e, n = unit(ra0, de0)
dA = 1000 / plx0
vA = float(A["radial_velocity"]) * r + K * dA * (float(A["pmra"]) / 1000 * e + float(A["pmdec"]) / 1000 * n)
co = []
for b in field:
    if not (12.67 <= float(b["parallax"]) <= 22.67):
        continue
    rb, eb, nb = unit(float(b["ra"]), float(b["dec"])); db = 1000 / float(b["parallax"])
    pe, pn = vA @ eb / (K * db) * 1000, vA @ nb / (K * db) * 1000   # mas/yr
    dv = K * db * math.hypot(float(b["pmra"]) - pe, float(b["pmdec"]) - pn) / 1000
    if dv < 3.0:
        co.append(dict(source_id=b["source_id"], d_deg=round(b["d_deg"], 3), plx=float(b["parallax"]), dv_tan=round(dv, 2),
                       G=b["phot_g_mean_mag"], rv=b["radial_velocity"]))
co.sort(key=lambda c: c["d_deg"])
area114 = math.pi * th ** 2
summ["carina_near"] = dict(
    comoving_dv_lt3=len(co), comoving_dv_lt0p82=sum(1 for c in co if c["dv_tan"] < 0.82),
    expected_within_114arcsec=len(co) * area114 / cap,
    expected_within_114arcsec_dv_lt0p82=sum(1 for c in co if c["dv_tan"] < 0.82) * area114 / cap,
    nearest=co[:10],
    note="0.82 km/s = the proper-motion selection threshold at 114″ (3.06 mas/yr at 17.67 mas); 3 km/s is wider, with a margin")
with open(os.path.join(OUT, "t7_carina_near_comoving.csv"), "w") as f:
    if co:
        w = csv.DictWriter(f, fieldnames=list(co[0].keys())); w.writeheader(); w.writerows(co)
json.dump(summ, open(os.path.join(OUT, "s7_summary.json"), "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: v for k, v in summ.items() if k != "A"}, ensure_ascii=False, indent=1))
