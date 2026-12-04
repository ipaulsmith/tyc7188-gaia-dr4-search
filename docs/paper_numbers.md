# Which script gives which number of the paper

Every number of the paper is listed here with the script that computes it and the place in
an output file where it can be read. "Line 4" means the fourth line of the file. A quoted
text such as "fixed weights peaks" is the label that starts the line. Paths are given from
the repository root.

Some numbers of the paper have no script in this package. They are listed once, in the
[README](../README.md), under "Known limits of version 1".

The script [`check_paper_numbers.py`](../check_paper_numbers.py) compares 54 of these numbers
with the output files in one run. It is described at the end of this page.

## Section 2: the search

| Number in the paper | Script | Output file (key or line) |
|---|---|---|
| 1065 + 1028 + 240 = 2333 records, 2258 stars, 2077 searched | `selection/s1_records.py` | `selection/out/s1_summary.json` (`records_by_type`, `unique_sources`, `primaries`) |
| 111 626 sources within 10 000 au | `selection/s2_neighbours.py` | `selection/out/s2_summary.json` (`other_sources_total`), `t2_cone_sources.csv` |
| 252 pairs around 244 stars. First pass kept one more pair | `selection/s3_select.py`, rules in `crit.py` | `selection/out/s3_summary.json` (`elbadry.bound_pairs`, `elbadry.primaries_with_companion`, `plan.bound_pairs`, `compare`), `t3_bound_elbadry.csv` |
| 209 / 33 / 1 / 1 systems of 4 / 5 / 6 / 7 stars | `selection/s4_nss.py`, `s4_count.py` | `selection/out/s4_summary.json` (`elbadry/dedup.by_bodies`), `t4_systems_elbadry_dedup.csv` |
| 214 / 28 / 1 / 1 without acceleration-only counts, five neighbours | `selection/s4_count.py`, `s9_candidates.py` | `s4_summary.json` (`elbadry/noacc.by_bodies`, `elbadry/dedup.groups_with_acc_only`), `s9_summary.json` (`by_bodies_without_acceleration`) |
| 194 / 32 / 1 / 1 without the 18 unreliable members, 16 systems below four | `selection/s9_candidates.py` | `selection/out/s9_summary.json` (`by_bodies_after_cleaning`, `members_unreliable`) |
| 244 systems, 501 members in the list | `selection/s9_candidates.py` | `s9_summary.json` (`systems`, `members`), `candidates_final.csv` |
| Table of the 35 systems with five or more stars | `preprint/table2.py` | prints the rows from `candidates_final.csv` |
| HIP 66514: two orbits (371 d and 11.6 d), significance 1.3, second orbit fails the strict criteria | `selection/s8_hip66514.py` | `selection/out/s8_summary.json` (`multi`, `k2_a0.strict_sample`) |
| Planted companions: 41 540 added, 39 294 within 10 000 au, 99.6 % kept | `selection/s6_inject.py` | `selection/out/s6_summary.json` (`injected` = 39 294, `elbadry.frac`), `t6_inject.csv` (39 294 rows). 41 540 = 2077 stars x `NPER` = 20 in the script, it is not printed in an output |
| 16 repeats, 5 chance neighbours, about 0.3 per search, all single sources | `selection/s5_fields.py`, `s5_shift.py` | `selection/out/s5_summary.json` (`shifts`, `expected_false_companions_10000au_per_search` = 0.3125 = 5/16), `t5_chance.csv` (5 rows, `b_bodies` = 1) |
| 95 % upper limit 0.19 per search | `selection/s5_shift.py` | `s5_summary.json` (`upper95_if_zero_independent` = 0.1875) |
| A moved to 2000 places, no chance neighbour | `selection/s7_tyc_field.py` | `selection/out/s7_summary.json` (`shifts`) |

## Section 3: TYC 7188-1606-1

| Number in the paper | Script | Output file (key or line) |
|---|---|---|
| Values in the table of Gaia DR4 data for TYC 7188-1606-1 (G, parallaxes, periods) | catalogue values, no computation | `novelty/compare_dr.md`, `novelty/raw/gaia_dr4_gaia_source.csv`, `recheck/nss_multiple_orbits.csv`, `candidates_final.csv` (system 1; G of D is 13.2151 there, the paper treats it as blended with C at 13.166) |
| Figure 1 | `preprint/fig1.py` (DR4 values written in the script) | `preprint/fig1.png`, `fig1.pdf` |
| Figure 2 | `preprint/fig2.py` | `preprint/fig2.png`, `fig2.pdf` |
| Figure 3, 43 epochs | `preprint/fig3.py` (reads `check2/data/rvs_C.csv`) | `preprint/fig3.png`, `fig3.pdf`. The script prints N = 43, K = -5.24 +- 0.64 (Gaia errors as given, no extra scatter) |
| 3.1 item 1: free fit period 477.3 d; wobble 3.05 +- 0.10 mas with the catalogue orbit shape (catalogue 3.04) | `recheck/astrometry.py`, `check2/check2_epoch_fit.py` | `recheck/astrometry_out.txt` (line "C plx ... a0 3.051 ... free P,e,tp": 477.30), `check2/check2_out.txt` (line 4). Also `orbits_extra/out/e1_astrometry.txt` (line 3) |
| 3.1 scan angle: 476 d and 3.01 mas with scan-angle terms. 476 d and 480 d, 2.4 +- 1.0 and 3.5 +- 0.2 mas along and across the C to D line | `check2/check2_epoch_fit.py` | `check2/check2_out.txt` (blocks 5 and 3). Also `orbits_extra/out/e1_astrometry.txt` (lines 54 and 55) |
| 3.1 item 2: four kinds of noise sets, 4000 each, for C and for A, none as strong | `orbits_extra/scripts/e1_astrometry.py` with `common.py` | `orbits_extra/out/e1_astrometry.txt` (lines 20 to 31, models `g` = random noise, `p` = shuffled residuals, `s1` and `s7` = signs flipped by groups of transits) |
| 3.1 item 2: control star D matched in 15 % and 42 % of the sets of the first two kinds, in none of the sign-flip sets | same | `orbits_extra/out/e1_astrometry.txt` (lines 36 to 39: 617, 1665, 0 and 0 of 4000) |
| 3.1 item 3: K = 5.3 +- 0.9 km/s with extra scatter fitted; 3.9 km/s predicted from astrometry | `recheck/velocity_c.py`, `orbits_extra/scripts/e2_rv.py` | `recheck/velocity_c_out.txt` (line "profile jitter fitted gamma K": 16.75, -5.311, errors 0.637, 0.915; with no extra scatter the line "jitter 0.0" gives -5.238 +- 0.645), `orbits_extra/out/e2_rv.txt` (line 49: 3.86 +- 0.13) |
| 3.1 item 3: astrometric orbit of C uses a mean velocity only as a correction | catalogue values | `recheck/nss_multiple_orbits.csv` (`rv_used` = 3 for C, 0 for A), Gaia DR4 data model, table `nss_multiple_orbits`, column `rv_used` |
| 3.1 item 3: 28 of 20 000 sign flips, 21 groups | `recheck/velocity_c.py` | `recheck/velocity_c_out.txt` (line "fixed 477 template null block: exc, draws, groups 28 20000 21") |
| 3.1 item 3: search with eccentric orbits in the velocities of C alone: best 492 d, 85 d almost as strong, noise as strong in about 2 % of trials, 85 d at noise level after the 477 d orbit is subtracted | `orbits_extra/scripts/e2_rv.py` | `orbits_extra/out/e2_rv.txt` (line 57: 491.5 d and 85.2 d; lines 59 and 60: 72 and 58 of 4000; lines 64 to 69). A scan with sinusoids gives 497.9 d (`recheck/velocity_c_out.txt`, line "fixed weights peaks") |
| 3.1 item 3: for A the best velocity phase is 35 to 38 d later than the astrometric one (periastron at -24.2 d from J2017.5 in the Gaia orbit) | `recheck/velocity_a.py` | `recheck/velocity_a_out.txt` (lines "periastron profiled best tp K, 2delta": 14.1 d and 10.3 d, 2 delta log L of 2.2 and 1.3) |
| 3.1 item 3: amplitude for A between 1.4 and 6.8 km/s | `recheck/velocity_a.py` | `recheck/velocity_a_out.txt` (lines "23 same transits extracted as single": 1.38, and "centres with inner term": 6.75) |
| 3.1 item 3: velocities of A: sinusoid scan strongest at 500 d, next at 53 d; a noiseless 505 d orbit on the same dates gives a peak near 53 d; with eccentric orbits 53 d is slightly stronger | `recheck/velocity_a.py`, `recheck/period_controls.py`, `orbits_extra/scripts/e2_rv.py` | `recheck/velocity_a_out.txt` (lines "period scan 500.16" and "injected noiseless eccentric outer"), `recheck/period_controls_out.txt`, `orbits_extra/out/e2_rv.txt` (line 14: 52.4 d at 25.1, 524.8 d at 23.4) |
| 3.2 Distance: -0.01 +- 0.10 mas in DR4, 5 to 8 sigma in DR2 and DR3 | `novelty/scripts/compare_dr.py` | `novelty/compare_dr.md` (DR2 +4.7 sigma, DR3 +8.3 sigma, DR4 -0.1 sigma) |
| 3.2 Line of sight: 14.4 km/s for A and 16.7 km/s for the blended spectrum of C and D, with the orbits fitted | `recheck/velocity_a.py`, `recheck/velocity_c.py` | `recheck/velocity_a_out.txt` (lines 1 to 4, gamma 14.36 to 14.41), `recheck/velocity_c_out.txt` (gamma 16.69) |
| 3.2 Line of sight: catalogue means 14.4 +- 0.4 and 15.0 +- 0.5 km/s | catalogue values | `novelty/compare_dr.md` (rows A DR4 and C DR4) |
| 3.2 Chance, Carina-Near: two stars, nearest 2.5 deg away, expected 8e-5 within 114 arcsec | `selection/s7_tyc_field.py` | `selection/out/s7_summary.json` (`carina_near`), `t7_carina_near_comoving.csv` |
| 3.3 Stability: ratio 29, limit 4.7, limit 13 to 17 | `preprint/stability.py` | `preprint/stability_out.txt` |

## Section 4: what is still open

| Number in the paper | Script | Output file (key or line) |
|---|---|---|
| Item 1: parallax of C 17.67 +- 0.10 mas, 17.28 +- 0.19 mas with scan-angle terms | `recheck/parallax_scan_terms.py` | `recheck/parallax_scan_terms_out.txt` |
| Item 1: resolved-pair parallaxes differ by 3.9 sigma | `novelty/scripts/compare_dr.py` lists the two `nss_resolved_pair` parallaxes | `novelty/compare_dr.md` (last block: 18.121 +- 0.197 and 16.948 +- 0.227 mas, difference 1.173 / 0.300) |
| Item 4: RUWE 2.76 (B) and 10.75 (D) | catalogue values | `candidates_final.csv` (system 1), `novelty/compare_dr.md` |

## The check of all numbers in one run

### `check_paper_numbers.py`

**Question.** Do the numbers printed in the paper agree with the output files of the package?

**Inputs.** The nine summaries `selection/out/s1_summary.json` to `selection/out/s9_summary.json` and [`candidates_final.csv`](../candidates_final.csv). The numbers of the paper are typed into the script (lines 47 to 92 for Part 1), and so are the starting values of Part 2 (lines 95 to 99, 123 to 126 and 134). The script needs only the Python standard library.

**Steps.**
1. `check(label, paper, found, tol)` compares one number of the paper with the number found and prints one line. `tol` is the allowed relative difference; 0 means the two must be equal. A rounded number of the paper gets a tolerance that fits its rounding, for example 1 % for the distance "57 pc" (pc is the parsec, about 206 000 au; au is the astronomical unit, the Earth-Sun distance) and 10 % for "about 5e35 J".
2. Part 1 (37 lines) covers the search of Section 2. Each number of the paper is compared with a key of a summary file:
   - `s1_summary.json`: 2333 records in `nss_multiple_orbits` (1065, 1028 and 240 by type), 2258 different stars, 2077 central stars searched.
   - `s2_summary.json`: 111 626 other sources within 10 000 au.
   - `s3_summary.json`: 252 pairs that pass the pair rule, around 244 central stars; 253 pairs in the first pass.
   - `s4_summary.json` and `s9_summary.json`: 209, 33, 1 and 1 candidate systems of 4, 5, 6 and 7 stars; 214, 28, 1 and 1 if an acceleration alone adds no star (5 neighbours concerned); 194, 32, 1 and 1 without the 18 members flagged as unreliable, with 16 systems falling below four stars; 244 systems and 501 members in the list.
   - `s8_summary.json`: for HIP 66514, the second orbit of 371 d, the significance 1.3, and the value `false` of the strict-sample flag.
   - `s6_summary.json`: 39 294 planted companions within 10 000 au, and the fraction kept, 0.996. The 41 540 planted in total are recomputed as 2077 times 20.
   - `s5_summary.json`: 16 repeats with shifted positions, 5 chance neighbours in all of them (about 0.3 per search), no repeat where a chance neighbour adds 2 or 3 stars, and the 95 % upper limit 3 / 16 = 0.19.
   - `s7_summary.json`: 2000 places tried around A with no chance neighbour; 2 Carina-Near look-alikes within 5 degrees, the nearest 2.5 degrees away, 8e-5 expected within 114 arcsec.
   - `candidates_final.csv`: 501 rows, 244 systems, 7 stars in system 1 (TYC 7188-1606-1), 35 systems with five or more stars.
3. Part 2 (17 lines and one note) covers Sections 3 and 4. It reads no file. It recomputes simple derived numbers from values stated in the paper: the parallax of A (the yearly apparent shift of a star, which gives its distance), 17.6675 mas (mas is a thousandth of an arcsecond, arcsec is 1/3600 of a degree); the separation of A and C on the sky, 114.009 arcsec; the group masses 2.1 and 0.8 solar masses of Section 3.2.
   - Distance 57 pc, separation of the two groups 6450 au (0.03 pc), and the depth 0.33 pc that corresponds to a parallax error of 0.103 mas.
   - Escape speed at this separation (the speed above which two bodies are not held together), 0.89 km/s, and the energy G M1 M2 / s, about 5e35 J.
   - Tidal radius (the distance beyond which the pull of the Galaxy is stronger than that of the system), 1.9 pc by the formula of Jiang and Tremaine (2010), and its ratio to the separation on the sky, 61.
   - Periods from Kepler's third law (the link between the size of an orbit, its period and the masses) with the separations on the sky: near 780 yr for B around A, 135 yr for D around C, 300 000 yr for the two groups.
   - A note line: the velocity difference of the two group centres on the sky, with the fixed mass fractions 0.17 and 0.25 of `preprint/fig1.py`, is 0.14 km/s. The paper quotes 0.17 km/s with a range of 0.04 to 0.39 from a run that varies the masses. The script checks only that 0.14 lies inside that range.
   - The stability numbers of Section 3.3, with the same formula as `preprint/stability.py`: period ratio 29, limit 4.7 for a circular outer orbit, limits 17 and 13 for the catalogue eccentricity (see [preprint.md](preprint.md)).
   - The two parallaxes of the resolved pair, 18.121 +- 0.197 and 16.948 +- 0.227 mas, differ by 3.9 sigma (3.9 times their combined error).
4. It prints the closing line and sets the exit code.

**Outputs.** Nothing is written. The script prints two headings and one line per number, of the form

```text
ok    systems in the list                                            paper 244                    found 244
ok    distance, pc                                                   paper 57                     found 56.60110372152257
```

A line that does not agree starts with `FAIL`. The last line is `All numbers agree.`, or `N failed` with the number of failed lines. The exit code is 0 if every line agrees and 1 if any line fails. With the files of this package all 54 checked lines read `ok`.

**In the paper.** The script produces no number of the paper; it compares them. Part 1 covers Section 2, Part 2 covers Sections 3 and 4. Its header names what it does not cover: the range 0.04 to 0.39 km/s, the group masses themselves, the two centre-of-mass cases 1.3 and 0.6 km/s, and the limits on Cb. The [README](../README.md) lists these under "Known limits of version 1".

**Run.** `python check_paper_numbers.py`, from the repository root. The file paths in the script are relative to that folder.

**Time.** under 1 second
