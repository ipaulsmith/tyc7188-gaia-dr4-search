# orbits_extra/: can noise alone produce the two long orbits

In [check2.md](check2.md) the 477 d orbit of star C is found again in the single Gaia measurements. This folder asks the opposite question: if there were no long orbit, how often would noise alone give a signal as strong? Thousands of simulated data sets without a long orbit are searched in exactly the same way as the real data, for C (477 d) and for A (505 d), first in the positions and then in the radial velocities. Star D, which should show no such orbit, is the control. The folder belongs to Section 3.1 of the paper ("Are the two long orbits real?"), paragraphs "Noise alone" and "Velocities". The stars are those of TYC 7188-1606-1, a candidate system of seven stars.

Words used on this page:

- transit: one pass of the star across the Gaia field of view. It gives one position along the scan direction and, for bright stars, one spectrum.
- CCD: one of the detectors the star crosses during a transit.
- semi-major axis: here the size of the wobble of the star's centre of light on the sky, in mas (written a0 in the reports).
- parallax: the yearly apparent shift of a star, which gives its distance.
- chi-square: a measure of how badly a model misses the data. Smaller is better.
- gain: how much the chi-square drops when an orbit is added.
- R: the gain of the best orbit divided by the chi-square without an orbit. It runs from 0 to 1, and a value near 1 means a strong signal.
- extra noise: a value added to the Gaia errors so that the model fits the data neither too well nor too badly.
- radial velocity: the speed along the line of sight, in km/s. K is the size of its swing over one orbit, and γ is its mean.
- false alarm: a signal that noise produces by chance.
- held-out: measurements kept out of the fit and used only to test its prediction.
- The four kinds of noise sets. `g`: random noise with the size of the transit errors plus the extra noise. `p`: the residuals of the real fit with the orbit, shuffled between transits. `s1` and `s7`: the same residuals left in place, with the sign flipped for whole groups of transits (groups separated by a gap longer than 1 d, or longer than 7 d). The last two keep the link between measurements taken close in time.

## Files

| File | What it is |
|---|---|
| [`scripts/common.py`](../orbits_extra/scripts/common.py) | shared catalogue values and functions, imported by the two scripts below |
| [`scripts/e1_astrometry.py`](../orbits_extra/scripts/e1_astrometry.py) | orbits of C and A, and the control D, from the positions of single transits |
| [`scripts/e2_rv.py`](../orbits_extra/scripts/e2_rv.py) | the same two orbits in the radial velocities of A and C |
| `out/e1_astrometry.txt` | saved report of `e1_astrometry.py` (115 lines) |
| `out/e2_rv.txt` | saved report of `e2_rv.py` (89 lines) |

The folder has no data of its own. The input files are in `check2/data/` and `check3/data/` and are described in [check2.md](check2.md). The random seeds are fixed in the scripts.

## Scripts

### `common.py`

**Question.** Which catalogue values and functions do the two scripts of this folder share?

**Inputs.** Nothing on import. When its loading functions are called: `check2/data/ast_C.csv`, `ast_D.csv`, `ast_A.csv` (positions, path given by the caller), `check2/data/rvs_C.csv` (velocities of C), `check3/data/rvs_A_double.csv` and `check3/data/rvs_A_single.csv` (velocities of A).

**Steps.** A helper module. It computes nothing by itself. In the order of the file:

1. Holds the Gaia DR4 catalogue orbits: C (`ORB_C`: period 477.309 d, semi-major axis 3.035 ± 0.102 mas, inclination 74.7 degrees), the outer orbit of A (`ORB_A_OUT`: 504.82 d, 4.024 mas, inclination 23.0 degrees), the inner astrometric orbit of A (`ORB_A_IN`: 17.447 d) and the spectroscopic orbit of the close pair in A (`SB2_A`: 17.434 d). A comment says the rows were taken from the Gaia archive on 2026-12-04.
2. Holds the Gaia DR4 source ids of A, B, C and D (`SRC`).
3. `load_ast`: reads the positions and makes one measurement per transit, the weighted mean over the CCDs AF1 to AF9. With `which='used'` only the CCDs that Gaia used count, with `'all'` every CCD with a finite value.
4. `kepler_E`, `orbit_XY`, `orbit_cols`: where a body is on a stretched orbit at a given time, and the four model columns of an orbit.
5. `base_cols`: the model without the long orbit: position, proper motion (the drift across the sky), parallax, and as options an acceleration, scan-angle terms and a fixed inner orbit.
6. `wls`, `a0_from_ABFG`, `inc_from_ABFG`, `jitter_for`: weighted least squares, the semi-major axis and the inclination from the four orbit coefficients, and the extra noise at which the chi-square per degree of freedom is 1.
7. `period_grid`, `trial_list`, class `Scanner`: the grid of trial periods and trial orbits, and a fast way to get the gain of every trial orbit for many data sets at once.
8. `groups_by_gap`: splits the measurements into groups separated by a gap in time.
9. `nu_of`, `rv_f`, `rv_cols`, `load_rv_C`, `load_rv_A`: the shape of a velocity curve and the readers of the radial velocities.
10. `sha256`: checksum of a file. The two scripts of this folder do not call it.

**Outputs.** None.

**In the paper.** No number by itself. Both scripts take the catalogue orbits from it.

**Run.** Not run on its own; imported by `e1_astrometry.py` and `e2_rv.py` (`from common import *`).

**Time.** Not run on its own.

### `e1_astrometry.py`

**Question.** Do the orbits of C (477 d) and of A (505 d) come out again when they are fitted from the positions of single transits, and how often would noise alone give such a signal?

**Inputs.** `check2/data/ast_C.csv`, `ast_D.csv`, `ast_A.csv`, read through `common.py`. No archive query.

**Steps.** Four blocks, numbered as in the report. Each kind of noise set is made 4000 times.

1. Fits the catalogue orbit shape to the transits of C and of A, and the orbit shape of C to the control D, and compares semi-major axis and inclination with the catalogue. This tests whether the catalogue orbits can be reproduced. For A the inner 17.45 d orbit stays in the model throughout.
2. False alarms. Builds one grid of 313 periods from 30 to 2500 d, 15 337 trial orbits in all, and finds the best orbit in the real data and in each of the 4000 sets of each of the four kinds, for C, A and D. It counts the sets whose R is not below the real one. This tests whether noise can imitate the orbit. A last line per star gives a rough chance value for normal noise from the number of independent trials.
3. Stability, for C and for A. Repeats the search and the fit with parts of the data left out (each of six blocks in time, each half in time, scans along and across the line from C to D, each of four sectors of scan angle), with other extra noise, with or without the acceleration term, and with all CCDs. This tests whether period and size of the orbit hang on one part of the data or on one assumption.
4. Held-out measurements, for C, A and D. Fits on a part of the transits and predicts the rest, in three ways: without an orbit, with the Gaia orbit shape, and "strict", where period and shape are searched again from the training part alone. This tests whether the orbit predicts data it has not seen.

**Outputs.** The printed report only, saved as `out/e1_astrometry.txt`. In block 2 the columns per noise kind are the median, the 99th percentile and the maximum of R in the simulated sets and the count "not below the real one". In block 3 the columns are: best period over the whole grid, the refined period in a window around the expected one with eccentricity and semi-major axis, and the semi-major axis with the catalogue shape.

**In the paper.** Section 3.1.

- "Noise alone": none of the 4000 sets of each of the four kinds is as strong as the real signal. C: lines 20 to 23 ("0 of 4000" four times, real R = 0.922 in line 19). A: lines 28 to 31 ("0 of 4000" four times, real R = 0.997 in line 27).
- "Noise alone", control D: its weak signal (R = 0.216, line 35) is matched in 617 of 4000 sets of kind `g` (15.43 %, line 36), in 1665 of 4000 of kind `p` (41.62 %, line 37) and in none of the sets of kinds `s1` and `s7` (lines 38 and 39). The paper gives this as 15 % and 42 %, and none of the sign-flip sets.
- "A new fit", second source for the wobble of C: line 3 (semi-major axis 3.051 ± 0.103 mas, chi-square 1065.3 without the orbit and 82.0 with it).
- "Scan angle", second source: line 54 (along the line from C to D: 476.3 d, 2.44 ± 0.96 mas with the catalogue shape) and line 55 (across: 480.2 d, 3.50 ± 0.19 mas).

Not quoted in the paper: the best periods of the search (C 478.7 d in line 18, A 504.2 d in line 26), the fit of A (semi-major axis 4.033 ± 0.026 mas, line 4) and of D (0.684 ± 0.331 mas, line 5), the stability tables (lines 45 to 83) and the held-out totals. In the totals the prediction error falls from 1.865 to 0.533 mas for C (line 97) and from 2.825 to 0.105 mas for A (line 106) when the Gaia orbit shape is used. For D it stays at 1.991 against 1.861 mas (line 115).

One thing the code does not explain: for the control D the sign-flip sets never reach the real R, while the first two kinds reach it often. The script prints the counts and gives no reason for the difference.

**Run.** From the package root: `cd orbits_extra && python scripts/e1_astrometry.py > out/e1_astrometry.txt`

**Time.** about 20 minutes (1228 s)

### `e2_rv.py`

**Question.** Do the radial velocities, taken alone, show the outer orbit of A (about 505 d) and the orbit of C (477 d), with the size that the positions predict, and can noise give the same signal?

**Inputs.** `check3/data/rvs_A_double.csv`, `check3/data/rvs_A_single.csv` and `check2/data/rvs_C.csv`, read through `common.py`. No archive query.

**Steps.** Two parts, A and C, each with a short opening and four numbered blocks. Each kind of noise set is made 4000 times.

Part A. The close pair Aa1 and Aa2 gives two sets of lines in the spectrum, so there are two kinds of measurement: 23 transits with two lines (two velocities each) and 11 transits where the lines are blended into one.

- Opening: decides which line belongs to which star from the inner 17.4 d orbit and compares the result with the Gaia flag `is_reordered`.
1. Prediction from the positions: computes the K that the Gaia astrometric orbit gives if the lines weigh as the light, tries it with both signs without any fitting, then lets K go free. This tests whether the velocities move as the positions say.
2. False alarms: searches for the outer period in the velocities alone (329 periods from 30 to 2500 d, 12 173 trial orbits) and compares R with the four kinds of noise sets.
3. Stability of K: fits K again for 14 selections and assumptions (other line labels, only two-line transits, only blended lines, floors for the noise, velocities extracted as for a single star, each of six blocks in time left out, the most precise blended measurement left out). This tests how much K depends on the choice of data.
4. Held-out measurements: fits on four fifths of the time span and predicts the fifth, with and without the outer orbit.

Part C. The spectrograph window takes in C and D together.

- Opening: counts the velocities and those with bit 56 set in `radial_velocity_status`, which the script calls the mark of the separation of a neighbouring spectrum. Computes the K predicted from the positions.
1. Prediction from the positions: the predicted K with both signs without fitting, then K free.
2. False alarms: period search in the velocities of C alone (323 periods, 11 951 trial orbits) against the four kinds of noise sets. Then the same search after the 477 d orbit is put into the base model, which tests whether the 85 d peak is left once the orbit is removed.
3. Stability of K: without the velocities with bit 56, with a floor for the noise, with each of six blocks in time left out, and with one velocity left out at a time.
4. Held-out measurements: K from four fifths, prediction of one fifth, with K fitted and with K taken from the positions.

**Outputs.** The printed report only, saved as `out/e2_rv.txt`. Stability rows give K with its 68 % interval, the fitted noise and "2ΔlnL", which says how much better the model with the orbit is than the model without it.

**In the paper.** Section 3.1, paragraph "Velocities".

- C, 3.9 km/s predicted from astrometry: line 49 (3.86 ± 0.13 km/s).
- C, search with eccentric orbits in the velocities alone, best period 492 d and 85 d almost as strong: line 57 (491.5 d with gain 20.9, 85.2 d with gain 20.5).
- C, noise as strong in about 2 % of trials: lines 59 and 60 (72 of 4000 for kind `g`, 58 of 4000 for kind `p`).
- C, the 85 d peak at the level of noise once the 477 d orbit is subtracted: lines 64 to 69 (gain 6.7 at 85.2 d, matched in 3012, 2982, 1944 and 1948 of 4000 sets).
- A, with eccentric orbits the 53 d peak slightly stronger than the one near 500 d: line 14 (52.4 d with gain 25.1, 524.8 d with gain 23.4).

Not quoted in the paper from this report: for A, the line labels agree with the Gaia flag for 23 of 23 transits (line 4), the K from the positions is 2.14 km/s (line 7) and the free K is -3.60 ± 0.80 km/s (line 10). The search in the velocities of A is matched by noise in 3, 1, 0 and 0 of 4000 sets (lines 16 to 19). The K of A runs from -1.44 km/s (line 30) to -6.73 km/s (line 26) over the selections, the same spread the paper quotes from `recheck/velocity_a.py`. For C the free K is -5.31 km/s with a 68 % interval from -6.21 to -4.41 (line 54), and with one velocity left out at a time K stays between 4.92 and 5.61 km/s (line 81).

The fitted K is negative for both stars. The script leaves the sign free and does not say what the sign means physically. The report shows only that the minus sign fits better than the plus sign: chi-square 39.0 against 87.0 for A (lines 8 and 9) and 30.6 against 83.4 for C (lines 52 and 53).

**Run.** From the package root: `cd orbits_extra && python scripts/e2_rv.py > out/e2_rv.txt`

**Time.** about 3 minutes (203 s)
