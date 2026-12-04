"""Check the numbers printed in the paper against the output files of this package.

Run from the package root:  python3 check_paper_numbers.py
Needs only the Python standard library. Prints one line per number and exits with
code 1 if any line fails.

Part 1 reads the summary files written by the search scripts and compares them with
the numbers quoted in the paper. Part 2 recomputes the simple derived numbers of
Sections 3 and 4 from the inputs stated in the paper (parallax, separations, masses).

Not covered here (see README, "Numbers without a script in this package"): the range
0.04 to 0.39 km/s, the group masses themselves, the centre-of-mass cases 1.3 and
0.6 km/s and the limits on Cb.
"""
import csv
import json
import math
import sys

FAILS = []


def load(name):
    with open("selection/out/" + name, encoding="utf-8") as f:
        return json.load(f)


def check(label, paper, found, tol=0.0):
    """tol is a relative tolerance; 0 means exact."""
    if isinstance(paper, (int, float)) and isinstance(found, (int, float)):
        ok = abs(found - paper) <= tol * abs(paper) + 1e-12
    else:
        ok = paper == found
    print("%s  %-62s paper %-22s found %s" % ("ok  " if ok else "FAIL", label, paper, found))
    if not ok:
        FAILS.append(label)


def counts(d):
    return [d.get(k, 0) for k in ("4", "5", "6", "7")]


print("Part 1. Search (Section 2): paper against output files\n")
s1, s2, s3, s4 = load("s1_summary.json"), load("s2_summary.json"), load("s3_summary.json"), load("s4_summary.json")
s5, s6, s7, s8, s9 = (load("s%d_summary.json" % i) for i in (5, 6, 7, 8, 9))

check("records in nss_multiple_orbits", 2333, s1["records_archive_count"])
check("records by type (1065, 1028, 240)", [1065, 1028, 240],
      [s1["records_by_type"][k] for k in ("OrbitalAlternativeMultiple", "SB1SB1", "SB2SB1")])
check("different stars", 2258, s1["unique_sources"])
check("central stars searched", 2077, s1["primaries"])
check("other sources within 10 000 au", 111626, s2["other_sources_total"])
check("pairs that pass the rule", 252, s3["elbadry"]["bound_pairs"])
check("central stars with a neighbour", 244, s3["elbadry"]["primaries_with_companion"])
check("first pass kept one more pair", 253, s3["plan"]["bound_pairs"])
check("systems of 4 / 5 / 6 / 7 stars", [209, 33, 1, 1], counts(s4["elbadry/dedup"]["by_bodies"]))
check("same, from the final list", [209, 33, 1, 1], counts(s9["by_bodies_before"]))
check("without acceleration-only counts", [214, 28, 1, 1], counts(s9["by_bodies_without_acceleration"]))
check("neighbours counted for acceleration only", 5, len(s9["members_counted_two_for_acceleration_only"]))
check("without unreliable members", [194, 32, 1, 1], counts(s9["by_bodies_after_cleaning"]))
check("members with unreliable astrometry", 18, len(s9["members_unreliable"]))
below4 = sum(v for k, v in s9["by_bodies_after_cleaning"].items() if int(k) < 4)
check("systems that fall below four stars", 16, below4)
check("systems in the list", 244, s9["systems"])
check("members in the list", 501, s9["members"])
check("HIP 66514: second orbit period, d", 371, float(s8["multi"][0]["period"]), 0.001)
check("HIP 66514: significance", 1.3, float(s8["multi"][0]["significance"]), 0.01)
check("HIP 66514: passes strict criteria", "false", s8["k2_a0"]["strict_sample"])
check("planted companions within 10 000 au", 39294, s6["injected"])
check("planted companions added (2077 x 20)", 41540, s1["primaries"] * 20)
check("fraction of planted companions kept", 0.996, s6["elbadry"]["frac"], 0.0005)
n_rep = len(s5["shifts"])
n_chance = sum(x["companions_10000au"] for x in s5["shifts"])
check("repeats with shifted positions", 16, n_rep)
check("chance neighbours in all repeats", 5, n_chance)
check("chance neighbours per search (about 0.3)", 0.3, n_chance / n_rep, 0.05)
check("repeats where a chance neighbour adds 2 or 3 stars", 0,
      sum(x["primaries_ge3_bodies_10000au"] for x in s5["shifts"]))
check("95% upper limit for zero cases in 16 repeats", 0.19, 3.0 / n_rep, 0.02)
check("places tried around A", 2000, s7["shifts"]["n"])
check("chance neighbours of A in these places", 0, s7["shifts"]["ge1_within_10000au"])
check("Carina-Near look-alikes within 5 deg", 2, s7["carina_near"]["comoving_dv_lt3"])
check("nearest look-alike, deg", 2.5, s7["carina_near"]["nearest"][0]["d_deg"], 0.02)
check("expected look-alikes within 114 arcsec", 8e-5, s7["carina_near"]["expected_within_114arcsec"], 0.01)

with open("candidates_final.csv", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))
check("rows in candidates_final.csv", 501, len(rows))
check("systems in candidates_final.csv", 244, len({r["system"] for r in rows}))
check("stars in system 1 (TYC 7188-1606-1)", 7, int(rows[0]["n_bodies"]))
check("systems with five or more stars (Table of 35)", 35,
      len({r["system"] for r in rows if int(r["n_bodies"]) >= 5}))

print("\nPart 2. TYC 7188-1606-1 (Sections 3 and 4): recomputed from stated inputs\n")
PLX = 17.6675           # mas, star A (Table 1)
SEP = 114.009           # arcsec, A to C
M_AB, M_CD = 2.1, 0.8   # solar masses, as stated in Section 3.2
G, MSUN, AU, PC, YR = 6.674e-11, 1.989e30, 1.496e11, 3.0857e16, 3.156e7
V1AU = 29.7847          # km/s, circular speed at 1 au around 1 solar mass

dist = 1000 / PLX
s_au = SEP * dist
check("distance, pc", 57, dist, 0.01)
check("separation of the groups, au", 6450, s_au, 0.001)
check("separation on the sky, pc", 0.03, s_au * AU / PC, 0.05)
check("depth from the parallax error (0.103 mas), pc", 0.33, 0.103 / PLX * dist, 0.01)
check("escape speed at this separation, km/s", 0.89, V1AU * math.sqrt(2 * (M_AB + M_CD) / s_au), 0.01)
check("G M1 M2 / s, J (about 5e35)", 5e35, G * M_AB * M_CD * MSUN ** 2 / (s_au * AU), 0.10)
r_tide = 1.7 * ((M_AB + M_CD) / 2) ** (1 / 3)   # Jiang & Tremaine (2010)
check("tidal radius, pc", 1.9, r_tide, 0.02)
check("tidal radius over separation on the sky", 61, r_tide / (s_au * AU / PC), 0.02)


def period_yr(sep_arcsec, mass):
    return math.sqrt((sep_arcsec * dist) ** 3 / mass)


check("period, B around A (1.917 arcsec), yr, near 780", 780, period_yr(1.917, M_AB), 0.05)
check("period, D around C (0.431 arcsec), yr, near 135", 135, period_yr(0.431, M_CD), 0.05)
check("period, the two groups, yr, near 300 000", 300000, period_yr(SEP, M_AB + M_CD), 0.05)

# sky motion of the two group centres, with the same mass fractions as fig1.py
A = (-102.24670, 33.41568)
B = (-94.58464, 28.03855)
C = (-103.54834, 34.91147)
DC = (11.972, -11.069)
ab = (A[0] + 0.17 * (B[0] - A[0]), A[1] + 0.17 * (B[1] - A[1]))
cd = (C[0] + 0.25 * DC[0], C[1] + 0.25 * DC[1])
dv = math.hypot(ab[0] - cd[0], ab[1] - cd[1]) * 4.74047 / PLX
print("note  velocity difference on the sky with fixed mass fractions: %.2f km/s "
      "(the paper quotes 0.17, range 0.04 to 0.39, from a run that varies the masses)" % dv)
check("this value is inside the quoted range 0.04 to 0.39", True, 0.04 <= dv <= 0.39)

P_OUT, P_IN, E_OUT = 504.8196, 17.43431, 0.44237


def limit(e, q):
    return (2.8 * (1 + q) ** (1 / 15) * (1 + e) ** 0.4 * (1 - e) ** -1.2) ** 1.5 / math.sqrt(1 + q)


check("period ratio 505 d / 17.4 d", 29, P_OUT / P_IN, 0.01)
check("stability limit, circular outer orbit", 4.7, limit(0, 0), 0.01)
check("stability limit, e = 0.44, upper end (17)", 17, limit(E_OUT, 0.0), 0.02)
check("stability limit, e = 0.44, lower end (13)", 13, limit(E_OUT, 1.0), 0.03)
check("resolved-pair parallaxes differ by, sigma", 3.9,
      (18.121 - 16.948) / math.hypot(0.197, 0.227), 0.01)

print("\n%d failed" % len(FAILS) if FAILS else "\nAll numbers agree.")
sys.exit(1 if FAILS else 0)
