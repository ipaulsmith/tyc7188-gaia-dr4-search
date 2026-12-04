# Reproducibility package: search of Gaia DR4 two-orbit stars for wide companions, and the seven-star candidate TYC 7188-1606-1

Gaia is a space telescope of the European Space Agency that measures where stars are and
how they move. Its fourth data release (DR4) has a table, `nss_multiple_orbits`, of stars
for which two orbits were fitted at once, which points to at least three stars in each. This
package searches around 2077 of these stars for wide companions: other stars at the same
distance that drift across the sky in the same way. The search gives a list of 244
candidate systems of four or more stars. The top entry, TYC 7188-1606-1, is a candidate
system of seven stars. Everything here is a candidate: the stars share distance and motion,
which is what a real system would show, but it does not prove that they orbit each other.

<p align="center">
  <img src="docs/img/tyc7188-model.png" alt="Model of the candidate seven-star system TYC 7188-1606-1" width="600">
</p>

<p align="center"><em>Model of the candidate system: seven stars in two groups, A with B and C with D. Solid lines are the three orbits measured by Gaia DR4 (17.4 d, 505 d and 477 d). Dashed and dotted lines are not measured and are drawn as circles. Orbit sizes and speeds are a scheme, not to scale.</em></p>

## The result in numbers

| Stars in the candidate system | 4 | 5 | 6 | 7 |
|---|---|---|---|---|
| Candidate systems | 209 | 33 | 1 | 1 |

That is 244 candidate systems with 501 member stars, listed in
[`candidates_final.csv`](candidates_final.csv). The list is an automatic selection, and
only the two top systems were checked one by one.

The paper is in [`preprint/tyc7188.pdf`](preprint/tyc7188.pdf).

## The top candidate, TYC 7188-1606-1

Gaia sees four points of light, A, B, C and D, in two groups 6450 au apart on the sky.
A holds three stars and C holds two: they are known only from their orbits. That makes
seven stars, four in group A+B and three in group C+D.

<p align="center">
  <img src="preprint/fig2.png" alt="Hierarchy of the candidate system: who orbits whom" width="720">
</p>
<p align="center"><em>Who orbits whom. Open circles are pairs, with the orbital period in days (d) or the separation on the sky. Filled circles are stars. Figure 2 of the paper.</em></p>

<p align="center">
  <img src="preprint/fig1.png" alt="The two groups on the sky and their motion over 1000 years" width="720">
</p>
<p align="center"><em>The two groups on the sky, as offsets from star A (North up, East left). The arrows show how far each group moves across the sky in 1000 years. They are almost equal and parallel: the groups move together. Right: each group enlarged. Figure 1 of the paper.</em></p>

<p align="center">
  <img src="preprint/fig3.png" alt="Radial velocities of star C against the phase of its 477 d orbit" width="720">
</p>
<p align="center"><em>A second look at one orbit. Dots: the speed of C towards or away from us (radial velocity), measured 43 times by Gaia DR4, against the place in its 477.3 d orbit. Line: the orbit found from the positions of C on the sky; only its size and the mean speed are fitted to the dots. Bottom: dots minus line. Figure 3 of the paper.</em></p>

## How it was computed, in plain words

A few words first. The *parallax* of a star is its small yearly shift on the sky; the nearer
the star, the larger the shift, so it gives the distance. The *proper motion* is the steady
drift of a star across the sky. Angles are in arcseconds (arcsec, 1/3600 of a degree) or in
thousandths of that (mas). Distances between stars are in astronomical units (au, the
distance from the Earth to the Sun).

| What we wanted to know | How it was computed | Script |
|---|---|---|
| Which stars to search | Every star for which Gaia DR4 gives two orbits at once, if its parallax is above 1 mas (nearer than 1000 parsec): 2077 stars | [`selection/s1_records.py`](selection/s1_records.py) |
| What lies next to each of them | Every Gaia source within 10 000 au on the sky. Radius of the circle in arcsec = 10 x parallax in mas | [`selection/s2_neighbours.py`](selection/s2_neighbours.py) |
| Is a neighbour at the same distance | The two parallaxes must differ by less than 3 times their combined error (6 times for pairs closer than 4 arcsec) | [`selection/crit.py`](selection/crit.py), [`selection/s3_select.py`](selection/s3_select.py) |
| Does it drift the same way | Difference of the two proper motions, in mas per year, must be at most 0.44 x parallax^1.5 / sqrt(separation in arcsec) + 2 x its error. The first term is the largest difference that an orbit of this size can cause (El-Badry et al. 2021) | [`selection/crit.py`](selection/crit.py), [`selection/s3_select.py`](selection/s3_select.py) |
| How many stars a group counts | A member with two orbits counts as 3 stars; with one orbit, an eclipse record or a measured acceleration as 2; otherwise as 1. Each partner in a Gaia resolved pair adds 1 | [`selection/s4_nss.py`](selection/s4_nss.py), [`selection/s4_count.py`](selection/s4_count.py) |
| How often the rule accepts a stranger by chance | Every central star is moved to 16 other places on the sky and the same rule is applied there. 5 chance neighbours in 16 repeats, about 0.3 per search | [`selection/s5_fields.py`](selection/s5_fields.py), [`selection/s5_shift.py`](selection/s5_shift.py) |
| Does the rule lose real companions | 20 artificial companions on random orbits are placed next to every star, with Gaia-like errors. The rule keeps 99.6 % of those within 10 000 au | [`selection/s6_inject.py`](selection/s6_inject.py) |
| Are the two long orbits of TYC 7188-1606-1 real | The orbits are fitted again from the single Gaia measurements, then compared with 4000 sets of pure noise for each of four kinds of noise. None is as strong | [`check2/check2_epoch_fit.py`](check2/check2_epoch_fit.py), [`orbits_extra/scripts/e1_astrometry.py`](orbits_extra/scripts/e1_astrometry.py) |
| How far and how wide | Distance in parsec = 1000 / parallax in mas = 57. Separation in au = angle in arcsec x distance in parsec = 114 x 56.6 = 6450 | [`check_paper_numbers.py`](check_paper_numbers.py) |
| Can the 17.4 d and 505 d orbits last | The period ratio is 505 / 17.4 = 29. The stability limit of Mardling and Aarseth (2001) for these orbits is 13 to 17, so the ratio is above it | [`preprint/stability.py`](preprint/stability.py) |

The full list, number by number, is in [docs/paper_numbers.md](docs/paper_numbers.md).
Every script is explained in the docs page of its folder (see the map below).

## Install

You need Python 3.12: the package was installed and tested with this version only.
From the repository folder:

```
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install --no-deps -e .
```

`requirements.txt` holds the exact versions the scripts were run with (numpy 1.26.4,
scipy 1.13.0, matplotlib 3.9.4, pytest and what they pull in). `uv.lock` holds the same
versions for `uv`. numpy has to stay below version 2: with numpy 2 the step
`selection/s7_tyc_field.py` writes its archive query differently and does not find the
saved answer.

## Quick start

Three commands. None of them needs the network.

**1. Check the numbers of the paper against the output files** (1 second):

```
.venv/bin/dr4-multiples check
```

It prints one line for each of 54 numbers and ends like this:

```
ok    stability limit, circular outer orbit                          paper 4.7                    found 4.685296148590822
ok    stability limit, e = 0.44, upper end (17)                      paper 17                     found 16.70167470846619
ok    stability limit, e = 0.44, lower end (13)                      paper 13                     found 12.657502522044961
ok    resolved-pair parallaxes differ by, sigma                      paper 3.9                    found 3.9026785046588626

All numbers agree.
```

**2. Show the candidate system of a star** (under 1 second):

```
.venv/bin/dr4-multiples system 5448465052078103040
```

The number is a Gaia DR4 source id (the catalogue number of a star). Any of the 501
members of the list works.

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

"sep, au" is the distance from the central star on the sky, in astronomical units (one
unit is the Earth to Sun distance). "stars" is how many stars this member counts for.

**3. Re-run every calculation of the paper and compare** (about 49 minutes):

```
.venv/bin/dr4-multiples reproduce
```

It copies the files to a temporary folder, runs all scripts there, and compares each file
they write with the one in the repository. Nothing in the repository is changed.

```
(the output of the full run is pasted here after the final run)
```

More options of the command (`--json`, `--live`, `--part`, the tests) are in
[docs/USAGE.md](docs/USAGE.md).

## Reproduce the paper step by step

`dr4-multiples reproduce` runs the 16 steps below, in this order, in a temporary copy.
You can also run them by hand in the repository: each step then overwrites its own output
in place, and `git status` shows whether anything changed. Use `python` from the
environment of the Install section (`.venv/bin/python`, or activate the environment first).

The search (Section 2 of the paper):

1. `cd selection && bash run_all.sh`
   Runs the eleven search scripts `s1` to `s9` from the saved answers of the Gaia archive
   in `selection/raw/`, with no network. Writes the tables, summaries and logs in
   `selection/out/`, among them the candidate list, and the checksum list
   `selection/SHA256SUMS`. Time: about 3 minutes (178 s).
   `bash run_all.sh --fresh` instead deletes `raw/` and `out/` and asks the Gaia archive
   again (1 to 2 hours; the archive may answer differently later). It also deletes the
   log of the original queries, so use it only in a copy of the repository.

The orbits of TYC 7188-1606-1 (Section 3.1):

2. `cd check2 && python check2_epoch_fit.py > check2_out.txt`
   Fits the 477 d orbit of star C again from the single Gaia measurements, and tests
   whether the neighbour star D, the scan direction or chance could fake it.
   Time: about 13 minutes (798 s).
3. `cd check2 && python check2_rv85.py > check2_rv85_out.txt`
   Finds where an 85 d peak in the velocities of C comes from.
   Time: about 4 minutes (241 s).
4. `cd orbits_extra && python scripts/e1_astrometry.py > out/e1_astrometry.txt`
   Asks how often noise alone gives an orbit as strong as the measured ones, from
   4000 simulated data sets per noise model, with star D as a control.
   Time: about 20 minutes (1228 s).
5. `cd orbits_extra && python scripts/e2_rv.py > out/e2_rv.txt`
   The same question for the velocities of A and C. Time: about 3 minutes (203 s).
6. `cd recheck && python astrometry.py > astrometry_out.txt`
   A second, separately written fit of the orbits from the positions.
   Time: about 3 minutes (190 s).
7. `cd recheck && python velocity_a.py > velocity_a_out.txt`
   A second, separately written test of the velocities of A. Time: 64 seconds.
8. `cd recheck && python velocity_c.py > velocity_c_out.txt`
   The same for the velocities of C. Time: 12 seconds.
9. `cd recheck && python period_controls.py > period_controls_out.txt`
   Checks which periods in the velocities of A are echoes of the observation dates.
   Time: 2 seconds.
10. `python recheck/parallax_scan_terms.py > recheck/parallax_scan_terms_out.txt`
    The distance of C with and without terms tied to the scan direction (Section 4).
    Run it from the repository root. Time: 4 seconds.

Distance and earlier Gaia releases (Section 3.2):

11. `cd novelty && python scripts/compare_dr.py`
    Compares what Gaia DR2, DR3 and DR4 say about the stars A, B, C and D. Writes
    `novelty/compare_dr.md`. Time: under 1 second.

Figures and the stability limit (Sections 3 and 3.3):

12. `cd preprint && python fig1.py` writes Figure 1 (`fig1.png`, `fig1.pdf`). Time: 4 seconds.
13. `cd preprint && python fig2.py` writes Figure 2. Time: 2 seconds.
14. `cd preprint && python fig3.py` writes Figure 3. Time: 5 seconds.
15. `cd preprint && python stability.py`
    Prints the stability limit of the orbits inside A (saved as `stability_out.txt`).
    Time: under 1 second.

`cd preprint && python table2.py` prints the rows of the paper's table of 35 systems from
`candidates_final.csv`.
It writes no file, so it is not among the steps.

The final check:

16. `python check_paper_numbers.py`
    Compares the numbers printed in the paper with the output files. Run it from the
    repository root. It ends with "All numbers agree." Time: under 1 second.

The times are from one full run on a laptop, at lowered priority (`taskpolicy -b` on macOS, which slows steps that read many small files). The whole run took 2936 s, about 49 minutes. Your times will differ.

What "identical" means in the summary line of `reproduce`: the file written by the re-run
has the same bytes as the file in the repository, so every number and every letter in it is
the same. The six figure files are counted apart ("figure files differ in bytes"), because
a figure file stores its creation date and the version of the plotting library inside: a
re-run gives the same picture but not the same bytes. Random seeds are fixed in the
scripts, so the simulations give the same numbers on every run.

One part alone: `.venv/bin/dr4-multiples reproduce --part check2` (parts: `search`,
`check2`, `orbits_extra`, `recheck`, `novelty`, `figures`).

Which script gives which number of the paper is listed in
[docs/paper_numbers.md](docs/paper_numbers.md).

## Map of the repository

| Folder or file | What it holds | Explained in |
|---|---|---|
| `candidates_final.csv` | the list of 244 candidate systems, one row per member star | [docs/selection.md](docs/selection.md) |
| `selection/` | the search: scripts `s1` to `s9`, the pair rule, saved answers of the Gaia archive (`raw/`), outputs (`out/`) | [docs/selection.md](docs/selection.md) |
| `check2/` | new fit of the 477 d orbit of star C, with the single Gaia measurements in `data/` | [docs/check2.md](docs/check2.md) |
| `check3/` | data only: single velocity measurements of star A | [docs/check2.md](docs/check2.md) |
| `orbits_extra/` | how often noise alone would give such orbits | [docs/orbits_extra.md](docs/orbits_extra.md) |
| `recheck/` | a second, separately written computation of the orbit fits and velocity tests | [docs/recheck.md](docs/recheck.md) |
| `novelty/` | Gaia DR2, DR3 and DR4 compared for the four resolved stars | [docs/novelty.md](docs/novelty.md) |
| `preprint/` | the paper, its figures and the scripts that draw them | [docs/preprint.md](docs/preprint.md) |
| `check_paper_numbers.py` | the check of the numbers of the paper | [docs/paper_numbers.md](docs/paper_numbers.md) |
| `src/`, `tests/` | the `dr4-multiples` command and its tests | [docs/USAGE.md](docs/USAGE.md) |
| `SHA256SUMS` | SHA-256 checksum of every file of the package | [docs/USAGE.md](docs/USAGE.md) |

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
- Machine-readable: [`CITATION.cff`](CITATION.cff).

Author: Pavel Rabtsevich.

The Zenodo archive holds version 1 in four files, because of an upload size limit. All four
unpack into the same folder, `tyc7188-gaia-dr4-search/`:

- `tyc7188-gaia-dr4-search-v1.tar.xz`: code, the paper, and all outputs except the two
  largest tables. Enough for `check_paper_numbers.py` and for reading the results.
- `tyc7188-gaia-dr4-search-v1-t2_cone_sources.tar.xz`: `selection/out/t2_cone_sources.csv`,
  all 111 626 sources within 10 000 au of the central stars.
- `tyc7188-gaia-dr4-search-v1-t3_pairs_all.tar.xz`: `selection/out/t3_pairs_all.csv`,
  every pair with the result of each condition.
- `tyc7188-gaia-dr4-search-v1-raw-cache.tar.xz`: `selection/raw/`, saved answers of the
  Gaia archive. Needed only to re-run the search without the network.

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

## Versions of this repository

The tag `v1` holds the files of the Zenodo archive, version 1, byte for byte. On `main`
the comments, messages and the text inside the output files were translated to English
afterwards and the outputs were written again by the scripts. The numbers did not change.

Three files are left exactly as they were first written: `selection/PREREG.md` (the plan
of the chance tests, in Russian), its checksum and time stamp `selection/PREREG.sha256.txt`,
and the query log `selection/out/queries.jsonl`. They are the record that the rules of the
tests were fixed before the tests ran. An English summary is in
[`selection/PREREG_EN_SUMMARY.md`](selection/PREREG_EN_SUMMARY.md).
