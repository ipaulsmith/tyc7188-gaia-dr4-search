# check2/: first check of the 477 d orbit of star C on the single Gaia measurements

The Gaia DR4 catalogue says that star C of TYC 7188-1606-1 (the top candidate of the search, a candidate system of seven stars) wobbles with a period of 477.31 d, which means an unseen companion (Cb in the paper). This folder asks whether that orbit is still there when it is fitted again from the single measurements of Gaia, and whether the close neighbour D, 0.43 arcsec away, could fake it. It belongs to Section 3.1 of the paper ("Are the two long orbits real?"). The same questions are answered a second time, with separately written code, in [recheck.md](recheck.md), and the false-alarm rates are in [orbits_extra.md](orbits_extra.md).

Words used on this page:

- transit: one pass of the star across the Gaia field of view. Each transit gives one position along the scan direction.
- CCD: one of the detectors the star crosses during a transit. The scripts average the CCDs AF1 to AF9 of a transit into one measurement.
- a0: the semi-major axis of the wobble of the star's centre of light on the sky, in mas (milliarcseconds).
- parallax: the yearly apparent shift of a star, which gives its distance.
- chi-square: a measure of how badly a model misses the data. Smaller is better.
- gain: how much the chi-square drops when an orbit is added to the model.
- extra noise: a value added to the Gaia errors, chosen so that the model with the orbit fits the data neither too well nor too badly.
- radial velocity: the speed of the star along the line of sight, in km/s. K is the size of its swing over one orbit.
- periodogram: a table of trial periods with a number that says how well each one fits.
- blended: the light of two stars falls into the same measurement.

## Files

| File | What it is |
|---|---|
| [`check2_epoch_fit.py`](../check2/check2_epoch_fit.py) | new fit of the orbit of C from the positions of single transits, eight numbered checks |
| [`check2_rv85.py`](../check2/check2_rv85.py) | the 477 d orbit and the 85 d peak in the radial velocities of C |
| `check2_out.txt` | saved report of `check2_epoch_fit.py` (44 lines) |
| `check2_rv85_out.txt` | saved report of `check2_rv85.py` (8 lines) |
| `periodogram_C.txt` | written by `check2_epoch_fit.py` in block 2: 260 trial periods from 60 to 2500 d (column `P_days`) with the best chi-square at each (column `chi2`). Read by `recheck/astrometry.py` |
| `periodogram_all.txt` | byte for byte the same as `periodogram_C.txt`. No script in the repository writes it and none reads it |
| `data/ast_C.csv`, `data/ast_D.csv`, `data/ast_A.csv` | Gaia DR4 epoch astrometry (archive product EPOCH_ASTROMETRY) of C, D and A: 125, 168 and 126 rows, one row per transit. The scripts use the per-CCD lists `centroid_pos_al`, `centroid_pos_error_al`, `scan_pos_angle`, `obs_time_tcb`, `used_by_agis_al` and the per-transit values `parallax_factor_al`, `obs_time_bary_corr`, `multipeak`, `blended`, `transit_id` |
| `data/rvs_C.csv` | Gaia DR4 epoch radial velocities of C (archive product EPOCH_PARAMETERS_RVS_SINGLE): 43 rows, all with `rv_validity_flag` = true. Columns used: `obs_time_rv`, `radial_velocity`, `radial_velocity_error`, `radial_velocity_status`. Also read by `preprint/fig3.py` |
| `../check3/data/rvs_A_double.csv` | Gaia DR4 epoch radial velocities of A for the 23 transits where the spectrum shows two sets of lines (the close pair Aa1 and Aa2). Columns used: `radial_velocity_primary`, `radial_velocity_secondary`, their errors and validity flags, `covariance_v1_v2`, `is_reordered`, `radial_velocity_single` with its error and flag, `obs_time_rv` |
| `../check3/data/rvs_A_single.csv` | Gaia DR4 epoch radial velocities of A for the 11 transits where the two sets of lines are blended into one. Same columns as `rvs_C.csv` |

The folder `check3/` holds only these two data files and no script. They are read by [`recheck/velocity_a.py`](../recheck/velocity_a.py) and by [`orbits_extra/scripts/common.py`](../orbits_extra/scripts/common.py). No script in the repository writes any of the data files: they are saved answers of the Gaia archive. They fall under the ESA Gaia terms of use, see "Data and licences" in the [README](../README.md).

## Scripts

### `check2_epoch_fit.py`

**Question.** If the orbit of C is fitted again from the positions of single transits, is the 477 d orbit still there, and can blended light from the neighbour D, the scan direction or chance produce it?

**Inputs.** `data/ast_C.csv`, `data/ast_D.csv`, `data/ast_A.csv`. No archive query. The catalogue orbits of C and A are written in the script.

**Steps.**

Before the numbered blocks, the function `load` turns every transit into one measurement: the weighted mean over the CCDs AF1 to AF9 that Gaia itself used in its solution (transits with fewer than three such CCDs are dropped). The model is the one of the Gaia DR4 documentation: position, proper motion (the drift of the star across the sky), parallax, a constant acceleration and, for an orbit, four orbit coefficients. The extra noise is set once, for the model with the catalogue orbit. The blocks carry the same numbers in the report.

1. Fits the orbit with the period and shape of the Gaia catalogue to these transits and compares a0 and the four orbit coefficients with the catalogue. This tests whether the catalogue orbit can be reproduced at all.
2. Searches for the period again on a grid of 260 periods from 60 to 2500 d and prints the four best. Then repeats the fit with the period held at 477.31 d and at 504.82 d, the period of star A (the code lets it move by 0.2 %). This tests whether 477 d is the best period and whether the period of A would do as well. Saves `periodogram_C.txt`.
3. Repeats the search and the catalogue fit on four parts of the data: transits scanned along the line from C to D (scan angle within 45 degrees of it), transits scanned across it, the first half in time and the second half. This tests whether the orbit depends on the scan direction or on one stretch of time.
4. Held-out check: fits the orbit to the transits Gaia used and compares the residuals of the transits Gaia rejected, with and without the orbit. This tests whether the orbit predicts measurements that took no part in the fit.
5. Adds terms tied to the scan angle (its second and third harmonics, which repeat two and three times per turn of the scan direction) and searches for the orbit again. A false signal from a close neighbour would be absorbed by these terms.
6. Star D: fits the orbit shape of C to the transits of D, searches D for its own best period, and compares the deviations of C and D on the transits they share. If the wobble of C came from blended light, D would show a mirrored wobble.
7. False alarm: shuffles the residuals of the model without an orbit between the transits of C 200 times and searches each shuffled set for an orbit. This tests how large a gain chance alone gives. The shuffled sets are searched on a coarser grid (70 periods, two eccentricities, 8 times of periastron) than the real data.
8. Star A: fits its two catalogue orbits (17.4 d and 504.8 d) to its own transits, then holds the outer period at 477.31 d and at 504.82 d, and searches for the outer period again. This tests whether the 505 d orbit of A and the 477 d orbit of C could be one shared fault.

**Outputs.** The printed report, saved as `check2_out.txt`, and `periodogram_C.txt`.

**In the paper.** Section 3.1, paragraphs "A new fit" and "Scan angle".

- Wobble of 3.05 ± 0.10 mas with the catalogue orbit shape, against 3.04 mas in the catalogue: `check2_out.txt`, line 4 (a0 3.051 ± 0.104).
- With scan-angle terms the orbit stays, 476 d and 3.01 mas: line 27 (block 5: best period 476.3 d, a0 3.01 mas).
- Along and across the line from C to D, 476 d and 480 d, 2.4 ± 1.0 and 3.5 ± 0.2 mas: lines 17 and 18 (block 3: 476.3 d and 2.44 ± 0.97 mas, 480.3 d and 3.50 ± 0.19 mas).

The other lines support these numbers and are not quoted in the paper:

- Line 1: 93 transits of C with accepted CCDs, 92 of them flagged as having two peaks.
- Line 6: chi-square 1065.3 without the orbit, 82.0 with it.
- Lines 9 to 14: best period of the new search 477.2 d (chi-square 81.8), next best 520.3 d (442.0). With the period held at 477.31 d the chi-square is 81.7, at 504.82 d it is 275.3.
- Lines 19 and 20: first half in time 460.0 d, second half 492.3 d.
- Lines 30 to 34: D with the period of C has a0 0.68 ± 0.33 mas and a gain of 3.4 for four parameters. The correlation of the deviations of D with the orbit of C is +0.01.
- Line 37: real gain 984, largest gain in 200 shuffled sets 288.
- Lines 40 to 44: A reproduces its catalogue orbits (a0 4.04 and 0.38 mas against 4.02 and 0.39). With the outer period held at 477.31 d the chi-square is 5417.4, at 504.82 d it is 95.1. The new search gives 505.5 d.

One result speaks against the orbit and is kept in the report: on the 27 transits that Gaia rejected, the orbit does not reduce the residuals (scatter 3.56 mas without the orbit, 4.13 mas with it, line 23). Of these 27 transits, 26 carry the Gaia flag `blended` (`recheck/astrometry_out.txt`, line 1).

**Run.** From the package root: `cd check2 && python check2_epoch_fit.py > check2_out.txt`

**Time.** about 13 minutes (798 s)

### `check2_rv85.py`

**Question.** Do the radial velocities of C follow the 477 d orbit, and is the peak near 85 d a second signal or an echo of the 477 d orbit produced by the dates of the observations?

**Inputs.** `data/rvs_C.csv`, rows with `rv_validity_flag` = true (all 43). The Gaia orbit of C and two velocities of C from the GALAH DR4 survey are written in the script.

**Steps.**

The report has no block numbers. It has eight lines, in this order.

1. Counts the velocities and prints their time span and median error (line 1).
2. Takes period, shape and phase from the Gaia orbit and fits only the amplitude K and the mean velocity, with the Gaia errors as given (line 2). This tests whether the velocities move in step with the orbit found from the positions.
3. Scans periods from 20 to 2000 d with a sine wave in the raw velocities and prints the four strongest peaks and the gain at 85 d (line 3).
4. Subtracts the 477 d orbit and scans the residuals in the same way (line 4). This tests what is left once the orbit is removed.
5. Puts a pure 477 d sine wave on the same dates and scans it (line 5). This shows at which periods the observing dates alone make a 477 d signal respond.
6. Shuffles the residuals 2000 times and counts how often the strongest peak of a shuffled set is as strong as the real one (line 6). This tests whether the strongest residual peak stands out from noise.
7. Predicts the velocity at the date of the GALAH spectrum of 2014 and compares it with the measured values. The spread comes from 4000 draws of the orbit within its catalogue errors (lines 7 and 8).

**Outputs.** The printed report only, saved as `check2_rv85_out.txt`.

**In the paper.** No number of the paper is taken from this report. It supports Section 3.1, paragraph "Velocities", whose numbers come from `recheck/velocity_c.py` and `orbits_extra/scripts/e2_rv.py`. What the report shows:

- Line 1: 43 velocities over 1958 d, median error 2.89 km/s.
- Line 2: K = -5.24 km/s, chi-square gain 66.0. `preprint/fig3.py` prints the same K for Figure 3.
- Line 3: peaks in the raw velocities at 497.9, 523.0, 472.8 and 549.4 d.
- Line 4: peaks after the orbit is subtracted at 77.4, 40.1, 46.4 and 85.4 d. The gain at 85 d falls from 49.9 to 12.3.
- Line 5: a pure 477 d sine wave responds at 477.5, 453.4, 501.6 and 430.6 d on these dates.
- Line 6: the strongest residual peak (18.1) is matched or beaten in 22.7 % of the shuffled sets, so it does not stand out.
- Line 7: for the GALAH date the orbit predicts 17.0 km/s (spread 13.7 to 20.0), measured 17.5 to 18.1 km/s. The GALAH comparison is not used in the paper.

**Run.** From the package root: `cd check2 && python check2_rv85.py > check2_rv85_out.txt`

**Time.** about 4 minutes (241 s)
