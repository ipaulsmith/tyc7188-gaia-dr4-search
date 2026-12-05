<h1 align="center">TYC 7188-1606-1</h1>

<p align="center">by Pavel Rabtsevich</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24843857"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24843857.svg" alt="Preprint DOI 10.5281/zenodo.24843857"></a>
  <a href="https://doi.org/10.5281/zenodo.24843286"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24843286.svg" alt="Archive DOI 10.5281/zenodo.24843286"></a>
  <a href="#install"><img src="https://img.shields.io/badge/python-3.12-blue" alt="Python 3.12"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-blue" alt="Code licence MIT"></a>
  <a href="#data-and-licences"><img src="https://img.shields.io/badge/results-CC%20BY%204.0-blue" alt="Results licence CC BY 4.0"></a>
</p>

<p align="center">
  <b>A candidate system of seven stars, found in a search of Gaia DR4</b><br>
  Reproducibility package of the paper
</p>

<p align="center">
  <a href="preprint/tyc7188.pdf">Paper (PDF)</a> &nbsp;·&nbsp;
  <a href="https://doi.org/10.5281/zenodo.24843857">Preprint DOI</a> &nbsp;·&nbsp;
  <a href="https://doi.org/10.5281/zenodo.24843286">Archive DOI</a> &nbsp;·&nbsp;
  <a href="docs/USAGE.md">Usage</a>
</p>

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: light)" srcset="docs/img/tyc7188-model-loop-light.webp">
    <img src="docs/img/tyc7188-model-loop-dark.webp" alt="Moving model of the candidate seven-star system TYC 7188-1606-1" width="592">
  </picture>
</p>
<p align="center">Seven stars in two groups. Solid lines: the three orbits measured by Gaia DR4. The grid shows the pull of gravity. Sizes and speeds are not to scale.</p>

## What this is

Gaia is a space telescope of the European Space Agency that measures where stars are and
how they move. Its fourth data release (DR4) has a table, `nss_multiple_orbits`, of stars
for which two orbits were fitted at once, which points to at least three stars in each.

This package searches around 2077 of these stars for wide companions: other stars at the
same distance that drift across the sky in the same way. The top entry of the resulting
list, TYC 7188-1606-1, is a candidate system of seven stars.

Everything here is a candidate. The stars share distance and motion, which is what a real
system would show, but that does not prove that they orbit each other.

## The result in numbers

| Stars in the candidate system | 4 | 5 | 6 | 7 |
|---|:-:|:-:|:-:|:-:|
| Candidate systems | 209 | 33 | 1 | 1 |

244 candidate systems with 501 member stars, listed in
[`candidates_final.csv`](candidates_final.csv). The list is an automatic selection; only
the two top systems were checked one by one.

## The top candidate

Gaia sees four points of light, A, B, C and D, in two groups 6450 au apart on the sky.
A holds three stars and C holds two: they are known only from their orbits. That makes
seven stars, four in group A+B and three in group C+D.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/fig2-dark.png">
  <img src="preprint/fig2.png" alt="Hierarchy of the candidate system: who orbits whom" width="100%">
</picture>
<p align="center">Who orbits whom. Open circles: pairs, with the orbital period in days (d) or the separation on the sky. Filled circles: stars.</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/fig1-dark.png">
  <img src="preprint/fig1.png" alt="The two groups on the sky and their motion over 1000 years" width="100%">
</picture>
<p align="center">The two groups on the sky, as offsets from star A. Arrows: the motion of each group in 1000 years, almost equal and parallel. Right: each group enlarged.</p>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/fig3-dark.png">
  <img src="preprint/fig3.png" alt="Radial velocities of star C against the phase of its 477 d orbit" width="100%">
</picture>
<p align="center">The speed of C towards or away from us, measured 43 times, against the place in its 477.3 d orbit. Line: the orbit found from the positions of C; only its size and the mean speed are fitted. Bottom: dots minus line.</p>

## How it was computed

The *parallax* of a star is its small yearly shift on the sky; the nearer the star, the
larger the shift, so it gives the distance. The *proper motion* is the steady drift of a
star across the sky. Angles are in arcseconds (arcsec, 1/3600 of a degree) or in
thousandths of that (mas). Distances between stars are in astronomical units (au, the
distance from the Earth to the Sun).

| Step | What it does | Script |
|---|---|---|
| Pick the stars | Takes every star with two orbits in Gaia DR4 that is nearer than 1000 parsec (parallax above 1 mas). There are 2077. | [`s1_records.py`](selection/s1_records.py) |
| Find the neighbours | Lists every Gaia star within 10 000 au of each of them. | [`s2_neighbours.py`](selection/s2_neighbours.py) |
| Same distance? | Keeps a neighbour if its parallax agrees within 3 errors. For pairs closer than 4 arcsec, within 6 errors. | [`crit.py`](selection/crit.py), [`s3_select.py`](selection/s3_select.py) |
| Same motion? | Keeps it if it drifts across the sky like the central star. A small difference is allowed, as much as an orbit can cause. The rule is from El-Badry et al. (2021): at most 0.44 × parallax^1.5 / √separation + 2 errors, in mas per year. | [`crit.py`](selection/crit.py), [`s3_select.py`](selection/s3_select.py) |
| Count the stars | A star with two orbits counts as 3. A star with one orbit, an eclipse or a measured acceleration counts as 2. Any other star counts as 1. Each partner in a Gaia resolved pair adds 1. | [`s4_nss.py`](selection/s4_nss.py), [`s4_count.py`](selection/s4_count.py) |
| Test for chance | Moves every star to 16 other places in the sky and searches again. 5 strangers got through in 16 runs, about 0.3 per search. | [`s5_fields.py`](selection/s5_fields.py), [`s5_shift.py`](selection/s5_shift.py) |
| Test for losses | Puts 20 fake companions on random orbits next to every star, with Gaia-like errors. The search keeps 99.6 % of those within 10 000 au. | [`s6_inject.py`](selection/s6_inject.py) |
| Check the two long orbits of TYC 7188-1606-1 | Fits them again from the single Gaia measurements. Then makes 4000 noise-only data sets for each of four kinds of noise. None gives an orbit as strong. | [`check2_epoch_fit.py`](check2/check2_epoch_fit.py), [`e1_astrometry.py`](orbits_extra/scripts/e1_astrometry.py) |
| Distance and gap | Distance = 1000 / parallax = 57 parsec. Gap = 114 arcsec × 56.6 parsec = 6450 au. | [`check_paper_numbers.py`](check_paper_numbers.py) |
| Can the 17.4 d and 505 d orbits last? | 505 / 17.4 = 29. The limit of Mardling and Aarseth (2001) for these orbits is 13 to 17, and 29 is above it. | [`stability.py`](preprint/stability.py) |

Every number of the paper and the script that gives it: [docs/paper_numbers.md](docs/paper_numbers.md).

## Install

Python 3.12 is needed: the package was installed and tested with this version only.
From the repository folder:

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install --no-deps -e .
```

`requirements.txt` holds the exact versions the scripts were run with (numpy 1.26.4,
scipy 1.13.0, matplotlib 3.9.4, pytest and what they pull in); `uv.lock` holds the same
versions for `uv`. numpy has to stay below version 2: with numpy 2 the step
`selection/s7_tyc_field.py` writes its archive query differently and does not find the
saved answer.

## Quick start

Three commands. None of them needs the network.

### 1. Check the numbers of the paper (1 s)

```bash
.venv/bin/dr4-multiples check
```

It prints one line for each of 54 numbers and compares each with the output files.

<details>
<summary>Output, last lines</summary>

```
ok    stability limit, circular outer orbit                          paper 4.7                    found 4.685296148590822
ok    stability limit, e = 0.44, upper end (17)                      paper 17                     found 16.70167470846619
ok    stability limit, e = 0.44, lower end (13)                      paper 13                     found 12.657502522044961
ok    resolved-pair parallaxes differ by, sigma                      paper 3.9                    found 3.9026785046588626

All numbers agree.
```

</details>

### 2. Show the candidate system of a star (< 1 s)

```bash
.venv/bin/dr4-multiples system 5448465052078103040
```

The number is a Gaia DR4 source id (the catalogue number of a star). Any of the 501
members of the list works.

<details>
<summary>Output</summary>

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

</details>

"sep, au" is the distance from the central star on the sky, in astronomical units.
"stars" is how many stars this member counts for.

### 3. Re-run every calculation of the paper and compare (about 59 minutes)

```bash
.venv/bin/dr4-multiples reproduce
```

It copies the files to a temporary folder, runs all scripts there, and compares each file
they write with the one in the repository. Nothing in the repository is changed. More
options (`--json`, `--live`, `--part`, the tests): [docs/USAGE.md](docs/USAGE.md).

<details>
<summary>Output</summary>

```
Working copy: <temporary folder> (1012 files, 1.4 s)
Python: <the Python of the environment>
[search] bash run_all.sh: ok (195.2 s)
[search] files written: 44, identical to the committed ones: 44, differ: 0, new: 0, figure files that differ: 0; time 195.2 s
[check2] python check2_epoch_fit.py: ok (912.3 s)
[check2] python check2_rv85.py: ok (249.6 s)
[check2] files written: 3, identical to the committed ones: 3, differ: 0, new: 0, figure files that differ: 0; time 1162.0 s
[orbits_extra] python scripts/e1_astrometry.py: ok (1742.8 s)
[orbits_extra] python scripts/e2_rv.py: ok (169.9 s)
[orbits_extra] files written: 2, identical to the committed ones: 2, differ: 0, new: 0, figure files that differ: 0; time 1912.7 s
[recheck] python astrometry.py: ok (169.9 s)
[recheck] python velocity_a.py: ok (49.9 s)
[recheck] python velocity_c.py: ok (12.9 s)
[recheck] python period_controls.py: ok (1.9 s)
[recheck] python recheck/parallax_scan_terms.py: ok (2.0 s)
[recheck] files written: 5, identical to the committed ones: 5, differ: 0, new: 0, figure files that differ: 0; time 236.7 s
[novelty] python scripts/compare_dr.py: ok (0.1 s)
[novelty] files written: 1, identical to the committed ones: 1, differ: 0, new: 0, figure files that differ: 0; time 0.1 s
[figures] python fig1.py: ok (1.9 s)
[figures] python fig2.py: ok (1.3 s)
[figures] python fig3.py: ok (2.1 s)
[figures] python stability.py: ok (0.0 s)
[figures] files written: 6, identical to the committed ones: 0, differ: 0, new: 0, figure files that differ: 6; time 5.3 s
    figure differs in bytes: preprint/fig1.pdf
    figure differs in bytes: preprint/fig1.png
    figure differs in bytes: preprint/fig2.pdf
    figure differs in bytes: preprint/fig2.png
    figure differs in bytes: preprint/fig3.pdf
    figure differs in bytes: preprint/fig3.png
[numbers] python check_paper_numbers.py: ok (0.1 s): All numbers agree.

Summary: 55 files identical, 0 differ, 0 new, 6 figure files differ in bytes; commands failed: 0; total time 3515.1 s
```

</details>

## Reproduce the paper step by step

`dr4-multiples reproduce` runs these 16 steps in this order, in a temporary copy. You can
also run them by hand: each command starts in the repository root, uses `python` from the
environment of the Install section, and overwrites its own output in place, so
`git status` shows whether anything changed.

| # | Command | What it does | Paper | Time |
|:-:|---|---|:-:|--:|
| 1 | `cd selection && bash run_all.sh` | Runs the whole search, scripts `s1` to `s9`. Uses the saved Gaia answers in `selection/raw/`. Writes the candidate list and the other tables to `selection/out/`, and the checksums to `selection/SHA256SUMS`. | 2 | 3 min |
| 2 | `cd check2 && python check2_epoch_fit.py > check2_out.txt` | Fits the 477 d orbit of C again from the single Gaia measurements. Checks whether D, the scan direction or chance could fake it. | 3.1 | 15 min |
| 3 | `cd check2 && python check2_rv85.py > check2_rv85_out.txt` | Finds where an 85 d signal in the speeds of C towards or away from us comes from. | 3.1 | 4 min |
| 4 | `cd orbits_extra && python scripts/e1_astrometry.py > out/e1_astrometry.txt` | Checks how often pure noise gives an orbit as strong as the real ones. 4000 fake data sets for each kind of noise, with D as a control. | 3.1 | 29 min |
| 5 | `cd orbits_extra && python scripts/e2_rv.py > out/e2_rv.txt` | The same check for the speeds of A and C. | 3.1 | 3 min |
| 6 | `cd recheck && python astrometry.py > astrometry_out.txt` | Fits the orbits from the positions again, with code written separately. | 3.1 | 3 min |
| 7 | `cd recheck && python velocity_a.py > velocity_a_out.txt` | Tests the speeds of A again, with code written separately. | 3.1 | 50 s |
| 8 | `cd recheck && python velocity_c.py > velocity_c_out.txt` | The same for the speeds of C. | 3.1 | 13 s |
| 9 | `cd recheck && python period_controls.py > period_controls_out.txt` | Finds which periods in the speeds of A are only echoes of the observing dates. | 3.1 | 2 s |
| 10 | `python recheck/parallax_scan_terms.py > recheck/parallax_scan_terms_out.txt` | Works out the distance of C with and without corrections tied to the scan direction. | 4 | 2 s |
| 11 | `cd novelty && python scripts/compare_dr.py` | Compares what Gaia DR2, DR3 and DR4 say about A, B, C and D. Writes `novelty/compare_dr.md`. | 3.2 | < 1 s |
| 12 | `cd preprint && python fig1.py` | Draws Figure 1 (`fig1.png`, `fig1.pdf`). | 3 | 2 s |
| 13 | `cd preprint && python fig2.py` | Draws Figure 2. | 3 | 1 s |
| 14 | `cd preprint && python fig3.py` | Draws Figure 3. | 3.1 | 2 s |
| 15 | `cd preprint && python stability.py` | Works out the stability limit of the orbits inside A. Saves `stability_out.txt`. | 3.3 | < 1 s |
| 16 | `python check_paper_numbers.py` | Checks every number in the paper against the output files. Ends with "All numbers agree." | | < 1 s |

Times are from one full run on a laptop at lowered priority (`taskpolicy -b` on macOS). The whole run took about 59 minutes. Yours will differ.

- `bash run_all.sh --fresh` deletes `raw/` and `out/` and asks the Gaia archive again
  (1 to 2 hours; the archive may answer differently later). It also deletes the log of
  the original queries, so use it only in a copy of the repository.
- `cd preprint && python table2.py` prints the rows of the paper's table of 35 systems
  from `candidates_final.csv`. It writes no file, so it is not among the steps.
- One part alone: `.venv/bin/dr4-multiples reproduce --part check2` (parts: `search`,
  `check2`, `orbits_extra`, `recheck`, `novelty`, `figures`).

"Identical" in the summary of `reproduce` means that the re-run wrote the same bytes as
the file in the repository. The six figure files are counted apart ("figure files differ
in bytes"): a figure file stores its creation date and the version of the plotting library,
so a re-run gives the same picture but not the same bytes. Random seeds are fixed in the
scripts, so the simulations give the same numbers on every run.

## Map of the repository

| Folder or file | What it holds | Explained in |
|---|---|---|
| `candidates_final.csv` | the list of 244 candidate systems, one row per member star | [selection.md](docs/selection.md) |
| `selection/` | the search: scripts `s1` to `s9`, the pair rule, saved answers of the Gaia archive (`raw/`), outputs (`out/`) | [selection.md](docs/selection.md) |
| `check2/` | new fit of the 477 d orbit of star C, with the single Gaia measurements in `data/` | [check2.md](docs/check2.md) |
| `check3/` | data only: single velocity measurements of star A | [check2.md](docs/check2.md) |
| `orbits_extra/` | how often noise alone would give such orbits | [orbits_extra.md](docs/orbits_extra.md) |
| `recheck/` | a second, separately written computation of the orbit fits and velocity tests | [recheck.md](docs/recheck.md) |
| `novelty/` | Gaia DR2, DR3 and DR4 compared for the four resolved stars | [novelty.md](docs/novelty.md) |
| `preprint/` | the paper, its figures and the scripts that draw them | [preprint.md](docs/preprint.md) |
| `check_paper_numbers.py` | the check of the numbers of the paper | [paper_numbers.md](docs/paper_numbers.md) |
| `src/`, `tests/` | the `dr4-multiples` command and its tests | [USAGE.md](docs/USAGE.md) |
| `docs/` | these pages, and in `docs/img/` the pictures of this page | [preprint.md](docs/preprint.md) |
| `SHA256SUMS` | SHA-256 checksum of every file of the package | [USAGE.md](docs/USAGE.md) |

In file names such as `t3_bound_elbadry.csv` the word "bound" means "passes the pair
rule of El-Badry et al. (2021)". It does not mean that the pair is shown to be bound.

## Data and licences

- Code (all `.py` and `.sh` files): MIT, see `LICENSE`.
- Results, tables, figures and text (including `candidates_final.csv`): CC BY 4.0.
- Gaia data (files in `selection/raw/`, `check2/data/`, `check3/data/`, `novelty/raw/`,
  `recheck/nss_multiple_orbits.csv` and Gaia columns inside the output tables) are
  subject to the ESA Gaia terms of use.
  Credit: ESA/Gaia/DPAC. Licence: CC BY-NC 3.0 IGO (reuse with credit, non-commercial).
  The licences above do not apply to these files.

This work uses data from the ESA mission Gaia, processed by the Gaia Data Processing
and Analysis Consortium (DPAC).

## How to cite

- Preprint: https://doi.org/10.5281/zenodo.24843857
- Code and data archive (version 1): https://doi.org/10.5281/zenodo.24843286
- Machine-readable: [`CITATION.cff`](CITATION.cff)

<details>
<summary>The four files of the Zenodo archive</summary>

Version 1 is split into four files because of an upload size limit. All four unpack into
the same folder, `tyc7188-gaia-dr4-search/`:

- `tyc7188-gaia-dr4-search-v1.tar.xz`: code, the paper, and all outputs except the two
  largest tables. Enough for `check_paper_numbers.py` and for reading the results.
- `tyc7188-gaia-dr4-search-v1-t2_cone_sources.tar.xz`: `selection/out/t2_cone_sources.csv`,
  all 111 626 sources within 10 000 au of the central stars.
- `tyc7188-gaia-dr4-search-v1-t3_pairs_all.tar.xz`: `selection/out/t3_pairs_all.csv`,
  every pair with the result of each condition.
- `tyc7188-gaia-dr4-search-v1-raw-cache.tar.xz`: `selection/raw/`, saved answers of the
  Gaia archive. Needed only to re-run the search without the network.

</details>

## Contributors

- Pavel Rabtsevich: author.
- AI tools, as the AI disclosure statement of the paper says: archive queries, analysis
  code, independent re-computation of the results, a review of the draft and a first draft
  of the text were produced with Claude Opus 5.5 and Claude Fable 5.2 (Anthropic),
  GPT-6.2 Astra (OpenAI) and Gemini 4 Carbon (Google). The author checked the text, the
  numbers and the references.

## Known limits of version 1

Some numbers of the paper have no script in this package:

- Section 3.2, motion on the sky (0.17 km/s, range 0.04 to 0.39, escape speed 0.89 km/s),
  the group masses 2.1 and 0.8 solar masses, the two centre-of-mass cases 1.3 and
  0.6 km/s, the tidal radius 1.9 pc and the factor 61. These come from a run that varies
  the masses and the light ratio of C and D. Its script is not in version 1 of this
  package. `check_paper_numbers.py` recomputes the escape speed, the tidal radius and the
  factor 61 from the stated masses.
- Section 4 item 3 (Cb about 0.09 solar masses if D gives about 10 % of the light,
  near 0.08 if D gives half or more). Script not in version 1, as above.
- Binding energy 5e35 J: G M1 M2 / s with 2.1 and 0.8 solar masses and s = 6450 au
  (recomputed in `check_paper_numbers.py`, as are the next two items).
- 0.33 pc and 0.03 pc (Section 4 item 1): distance error from the DR4 parallax
  difference error 0.103 mas at 17.67 mas, and 6450 au in parsec.
- Periods 780 yr, 135 yr and 300 000 yr (Section 3.3): Kepler's third law with the
  separations on the sky and the masses above.

## Versions of this repository

The tag `v1` holds the files of the Zenodo archive, version 1, byte for byte. On `main`
the comments, messages and the text inside the output files were translated to English
afterwards and the outputs were written again by the scripts. The numbers did not change.

Three files are left exactly as they were first written: `selection/PREREG.md` (the plan
of the chance tests, in Russian), its checksum and time stamp `selection/PREREG.sha256.txt`,
and the query log `selection/out/queries.jsonl`. They are the record that the rules of the
tests were fixed before the tests ran. An English summary is in
[`selection/PREREG_EN_SUMMARY.md`](selection/PREREG_EN_SUMMARY.md).
