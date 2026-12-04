# Reproducibility package: search of Gaia DR4 two-orbit stars for wide companions, and the seven-star candidate TYC 7188-1606-1

## The `dr4-multiples` command (this private repository)

Code, cached Gaia archive answers and outputs behind a search of Gaia DR4 for systems of
four or more stars, and its top candidate, TYC 7188-1606-1 (a candidate system of seven
stars). The `dr4-multiples` command checks the numbers of the paper, re-runs the published
scripts in a temporary copy, and shows the candidate system of any star of the list.
The published files are byte for byte those of Zenodo version 1 (in this file only this
section is added); the command is a layer on top and changes none of them.

### Installation

Python 3.9 or newer (tested with Python 3.12). From the repository folder:

```
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install --no-deps -e .
```

`requirements.txt` holds the exact versions used here (numpy 1.26.4, scipy 1.13.0,
matplotlib 3.9.4, pytest and what they pull in). `uv.lock` holds the same three versions
for `uv`. numpy has to stay below 2, see "How to re-run" below.

### Quick start

```
.venv/bin/dr4-multiples check
.venv/bin/dr4-multiples system 5448465052078103040
.venv/bin/dr4-multiples reproduce
```

- `check` compares the numbers printed in the paper with the output files. It ends with
  "All numbers agree." and exit code 0.
- `system <Gaia DR4 source id>` shows the candidate system that has this star as a member.
  It works offline for the 501 members of `candidates_final.csv`. Add `--json` for machine
  output. Add `--live` to apply the same rules to any Gaia DR4 source with read-only
  queries of the Gaia archive.
- `reproduce` copies the published files to a temporary folder, runs there the commands of
  "How to re-run" below, and reports which outputs are identical to the published ones.
  It writes nothing into this folder. `--part NAME` runs one part, `--list` shows the parts.

Output of the second command:

```
Candidate system 1 of 244 in the published list (Gaia DR4, version 1)
Stars counted: 7
Central star: Gaia DR4 5448465052078103040

Gaia DR4 source id   role                   stars  why                          sep, au  flags
5448465052078103040  central star               3  two orbits                       0.0  -
5448465052078627584  neighbour                  1  single source                  108.6  -
5448465189517583360  neighbour                  2  one orbit                     6453.0  -
5448465189517583232  resolved pair partner      1  listed in nss_resolved_pair   6466.0  -

Orbit solutions in Gaia DR4 (P in days):
  5448465052078103040: OrbitalAlternativeMultiple P=504.820+17.447; SB2 P=17.434
  5448465189517583360: OrbitalAlternativeAcceleration P=477.309

Without members flagged as unreliable astrometry: 7 stars
If acceleration alone adds no star: 7 stars
Data: published list, version 1 (candidates_final.csv)
Note: one of the two top systems of the list, checked by hand for the paper
```

Tests: `.venv/bin/python -m pytest` (add `-m "not live"` to leave out the tests that query
the Gaia archive).

### Documentation

- How to use the command, in plain Russian: [docs/USAGE.md](docs/USAGE.md).
- Every script explained, in plain Russian: start at [docs/START.md](docs/START.md).

### Licence

Code: MIT, see `LICENSE`. Results, tables, figures and text: CC BY 4.0. Gaia data: ESA Gaia
terms of use. The full statement is in "Licences" at the end of this file.

### How to cite

- Preprint: https://doi.org/10.5281/zenodo.24843857
- Code and data archive: https://doi.org/10.5281/zenodo.24843286
- Machine-readable: `CITATION.cff`.

### What is not in the Zenodo package

`src/`, `tests/`, `pyproject.toml`, `requirements.txt`, `uv.lock`, `CITATION.cff`, `docs/`,
`unpublished/` and this section. Everything below this section is the README of the
published package, unchanged.

Version 1, December 2026. Author: Pavel Rabtsevich.

Preprint: https://doi.org/10.5281/zenodo.24843857
This archive: https://doi.org/10.5281/zenodo.24843286

## What this is

Queries, scripts, cached Gaia archive answers, outputs and checksums behind the preprint
on a search of the Gaia DR4 table `nss_multiple_orbits` for wide co-moving companions,
and on its top candidate, TYC 7188-1606-1 (two co-moving groups, a candidate system of
seven stars).

The candidate list (`candidates_final.csv`, 244 systems, 501 members) is an automatic
selection. It was not vetted one by one. Only the two top systems were checked by hand.

Language: comments in most scripts and the text of most output files are in Russian.
Numbers, column names and JSON keys are language independent. The table below quotes
the key or the line where each number sits. Scripts in `recheck/` and `preprint/` are in
English.

In file names such as `t3_bound_elbadry.csv` the word "bound" means "passes the pair
rule of El-Badry et al. (2021)". It does not mean that the pair is shown to be bound.

## Files on Zenodo

The package is split into four files, because of an upload size limit. All four unpack
into the same folder, `tyc7188-gaia-dr4-search/`.

- `tyc7188-gaia-dr4-search-v1.tar.xz`: code, the paper, and all outputs except the two
  largest tables. Enough for `check_paper_numbers.py` and for reading the results.
- `tyc7188-gaia-dr4-search-v1-t2_cone_sources.tar.xz`: `selection/out/t2_cone_sources.csv`,
  all 111 626 sources within 10 000 au of the central stars.
- `tyc7188-gaia-dr4-search-v1-t3_pairs_all.tar.xz`: `selection/out/t3_pairs_all.csv`,
  every pair with the result of each condition.
- `tyc7188-gaia-dr4-search-v1-raw-cache.tar.xz`: `selection/raw/`, cached answers of the
  Gaia archive. Needed only to re-run the search without the network.
- `candidates_final.csv`: the candidate list, also inside the first file.
- `SHA256SUMS` inside the first file lists the files of all four.

## Folder map

| Path | Content |
|---|---|
| `candidates_final.csv` | the candidate list (copy of `selection/out/candidates_final.csv`) |
| `selection/` | the search: `s1` to `s9` scripts, `crit.py` (pair rules), `gtap.py` (archive access with cache), `run_all.sh` |
| `selection/out/` | outputs of both rule variants (`elbadry` is the one used in the paper, `plan` is the first pass), summaries `s*_summary.json`, logs, `queries.jsonl` (every ADQL query with time and checksum) |
| `selection/raw/` | cached answers of the Gaia archive (862 files, 24 MB). Can be dropped: the scripts then query the archive again |
| `selection/PREREG.md` | test design written before the first test runs (Russian, unedited), with `PREREG.sha256.txt` and `PREREG_EN_SUMMARY.md` |
| `check2/` | new fit of the 477 d orbit of C from DR4 epoch astrometry, velocity periodogram, epoch data in `check2/data/` |
| `check3/data/` | DR4 epoch radial velocities of A (input for `recheck/velocity_a.py` and `orbits_extra/`) |
| `orbits_extra/` | noise-only runs for the astrometric and velocity period searches, control on star D |
| `recheck/` | independent re-computation of the astrometric fits and of the velocity tests for C and A |
| `novelty/` | comparison of Gaia DR2, DR3 and DR4 solutions for A, B, C and D |
| `preprint/` | the paper (`tyc7188.pdf`, `tyc7188.tex`, `references.bib`), figure scripts `fig1.py`, `fig2.py`, `fig3.py`, figures, `stability.py` |
| `check_paper_numbers.py` | compares the numbers printed in the paper with the output files and recomputes the simple derived ones |
| `SHA256SUMS` | SHA-256 of every file in this package |

## Number in the paper, script, output

Section 2, the search.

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

Section 3, TYC 7188-1606-1.

| Number in the paper | Script | Output file (key or line) |
|---|---|---|
| Table 1 values (G, parallaxes, periods) | catalogue values, no computation | `novelty/compare_dr.md`, `novelty/raw/gaia_dr4_gaia_source.csv`, `recheck/nss_multiple_orbits.csv`, `candidates_final.csv` (system 1; G of D is 13.2151 there, the paper treats it as blended with C at 13.166) |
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

Section 4.

| Number in the paper | Script | Output file (key or line) |
|---|---|---|
| Item 1: parallax of C 17.67 +- 0.10 mas, 17.28 +- 0.19 mas with scan-angle terms | `recheck/parallax_scan_terms.py` | `recheck/parallax_scan_terms_out.txt` |
| Item 1: resolved-pair parallaxes differ by 3.9 sigma | `novelty/scripts/compare_dr.py` lists the two `nss_resolved_pair` parallaxes | `novelty/compare_dr.md` (last block: 18.121 +- 0.197 and 16.948 +- 0.227 mas, difference 1.173 / 0.300) |
| Item 4: RUWE 2.76 (B) and 10.75 (D) | catalogue values | `candidates_final.csv` (system 1), `novelty/compare_dr.md` |

Numbers without a script in this package:

- Section 3.2, motion on the sky (0.17 km/s, range 0.04 to 0.39, escape speed 0.89 km/s),
  the group masses 2.1 and 0.8 solar masses, the two
  centre-of-mass cases 1.3 and 0.6 km/s, the tidal radius 1.9 pc and the factor 61.
  These come from a run that varies the masses and the light ratio of C and D. Its
  script is not in version 1 of this package. `check_paper_numbers.py` recomputes the
  escape speed, the tidal radius and the factor 61 from the stated masses.
- Section 4 item 3 (Cb about 0.09 solar masses if D gives about 10 % of the light,
  near 0.08 if D gives half or more). Script not in version 1, as above.
- Binding energy 5e35 J: G M1 M2 / s with 2.1 and 0.8 solar masses and s = 6450 au
  (recomputed in `check_paper_numbers.py`, as are the next two items).
- 0.33 pc and 0.03 pc (Section 4 item 1): distance error from the DR4 parallax
  difference error 0.103 mas at 17.67 mas, and 6450 au in parsec.
- Periods 780 yr, 135 yr and 300 000 yr (Section 3.3): Kepler's third law with the
  separations on the sky and the masses above.

## Quick check

```
python3 check_paper_numbers.py
```

It needs only the standard library, takes a second, prints one line per number and
ends with "All numbers agree."

## How to re-run

Python 3.9 or newer. Packages: `numpy` and `scipy` (run here with Python 3.12,
numpy 1.26.4, scipy 1.13.0) and `matplotlib` for the figures (3.9.4). Use numpy 1.x:
with numpy 2 the step `selection/s7_tyc_field.py` writes its query differently and
misses the cached answer.

Search, from cached archive answers, a few minutes, no network needed:

```
cd selection
bash run_all.sh
```

Search from scratch (deletes `raw/` and `out/`, queries the Gaia archive, 1 to 2 hours):

```
cd selection
bash run_all.sh --fresh
```

`run_all.sh` uses `python3`. Another interpreter: `PY=/path/to/python bash run_all.sh`.
In this package copy two lines of `run_all.sh` differ from the original: the default
interpreter, and the internal report (not included) is removed from the checksum line.
`selection/SHA256SUMS` is the original list. It names the original `run_all.sh` and
`REPORT.md`, so these two entries do not match the package.

Checks of the orbits:

```
cd check2 && python3 check2_epoch_fit.py > check2_out.txt
cd check2 && python3 check2_rv85.py > check2_rv85_out.txt
cd orbits_extra && python3 scripts/e1_astrometry.py > out/e1_astrometry.txt
cd orbits_extra && python3 scripts/e2_rv.py > out/e2_rv.txt
cd recheck && python3 astrometry.py > astrometry_out.txt
cd recheck && python3 velocity_a.py > velocity_a_out.txt
cd recheck && python3 velocity_c.py > velocity_c_out.txt
cd recheck && python3 period_controls.py > period_controls_out.txt
python3 recheck/parallax_scan_terms.py > recheck/parallax_scan_terms_out.txt
cd novelty && python3 scripts/compare_dr.py
```

The two `orbits_extra` scripts run thousands of simulated data sets and take the
longest. Random seeds are fixed in the scripts.

Figures and the stability limit:

```
cd preprint
python3 fig1.py
python3 fig2.py
python3 fig3.py
python3 stability.py
```

## Licences

- Code (all `.py` and `.sh` files): MIT, see `LICENSE`.
- Results, tables, figures and text (including `candidates_final.csv`): CC BY 4.0.
- Gaia data (files in `selection/raw/`, `check2/data/`, `check3/data/`, `novelty/raw/`,
  `recheck/nss_multiple_orbits.csv` and Gaia columns inside the output tables) are
  subject to the ESA Gaia terms of use.
  Credit: ESA/Gaia/DPAC. Licence: CC BY-NC 3.0 IGO (reuse with credit, non-commercial).
  The licences above do not apply to these files.

This work uses data from the ESA mission Gaia, processed by the Gaia Data Processing
and Analysis Consortium (DPAC).
