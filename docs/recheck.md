# recheck/: independent re-computation of the orbit fits and the velocity tests

The questions of [check2.md](check2.md) and [orbits_extra.md](orbits_extra.md) are answered here a second time, with code written separately: is the 477 d orbit of star C in the single Gaia positions, and do the radial velocities of C and of A follow the two long orbits? If two separately written programs give the same numbers, an error in one of them is unlikely. Most numbers that Section 3.1 of the paper ("Are the two long orbits real?") quotes for the velocities come from this folder, as do two numbers of Section 3.2 and one of Section 4. The stars are those of TYC 7188-1606-1, a candidate system of seven stars.

The reports of this folder are raw: short labels followed by long numbers and lists in square brackets. Each script section below says which label and which line to read.

Words used on this page:

- transit: one pass of the star across the Gaia field of view. It gives one position along the scan direction and, for bright stars, one spectrum.
- CCD: one of the detectors the star crosses during a transit.
- a0: the semi-major axis of the wobble of the star's centre of light on the sky, in mas (milliarcseconds).
- parallax (`plx`): the yearly apparent shift of a star, which gives its distance.
- chi-square (`chi`, `chi2`): a measure of how badly a model misses the data. Smaller is better.
- radial velocity: speed along the line of sight, in km/s. `gamma` is its mean, K is the size of its swing over one orbit.
- extra noise (`jitter`): a value added to the Gaia errors and fitted from the data.
- `2dlogL`, `2delta`: how much better the model with the orbit (or with one more free value) is than the model without it. Larger is better.
- periastron: the point of an orbit where the two bodies are closest. `tp` is its time, in days from J2017.5.
- sign flips: a way to make data with no signal. The residuals stay in place, and the sign is flipped at random for whole groups of measurements taken close in time. The script then counts how often such a set gives a signal as strong as the real one (a false alarm).

## Files

| File | What it is |
|---|---|
| [`astrometry.py`](../recheck/astrometry.py) | second reduction of the transits, orbit fits of C and A, test on D, sign-flip test for C |
| [`velocity_a.py`](../recheck/velocity_a.py) | the 505 d orbit in the radial velocities of A |
| [`velocity_c.py`](../recheck/velocity_c.py) | the 477 d orbit in the radial velocities of C |
| [`period_controls.py`](../recheck/period_controls.py) | period scan of the velocities of A under six choices of inner orbit and noise |
| [`parallax_scan_terms.py`](../recheck/parallax_scan_terms.py) | parallax of C with and without scan-angle terms |
| `astrometry_out.txt` | saved report of `astrometry.py` (22 lines) |
| `velocity_a_out.txt` | saved report of `velocity_a.py` (38 lines) |
| `velocity_c_out.txt` | saved report of `velocity_c.py` (21 lines) |
| `period_controls_out.txt` | saved report of `period_controls.py` (27 lines) |
| `parallax_scan_terms_out.txt` | saved report of `parallax_scan_terms.py` (3 lines) |
| `nss_multiple_orbits.csv` | the two rows of the Gaia DR4 table `nss_multiple_orbits` for A (solution type OrbitalAlternativeMultiple) and C (OrbitalAlternativeAcceleration), 42 columns. No script in the repository writes it: it is a saved answer of the Gaia archive. `velocity_c.py` reads the orbit of C, its errors and the column `correlations` from it |

`nss_multiple_orbits.csv` is also a source for the paper. Its column `rv_used` is 3 for C and 0 for A, which Section 3.1, paragraph "Velocities", refers to, and its periods are those of the paper's table of Gaia DR4 data. The input positions and velocities are in `check2/data/` and `check3/data/` and are described in [check2.md](check2.md).

## Scripts

### `astrometry.py`

**Question.** Does a second, separately written reduction of the same transits give the same orbits of C (477 d) and A (505 d), and does star D or noise imitate the orbit of C?

**Inputs.** `check2/data/ast_C.csv`, `ast_D.csv`, `ast_A.csv` and `check2/periodogram_C.txt` (written by `check2/check2_epoch_fit.py`). The catalogue orbits and the extra noise (0.314 mas for C, 0.079 mas for A, 1.44 mas for D, the values printed in `check2/check2_out.txt`) are written in the script.

**Steps.**

1. `read`: turns every transit into one measurement, the weighted mean over the CCDs AF1 to AF9 that Gaia used. Prints for C, D and A the number of transits used, how many carry the flags for two peaks (`MP`) and `blend`, and the number of transits Gaia did not use (`held`). Lines 1 to 3.
2. C: fits the catalogue orbit shape and prints parallax, the four orbit coefficients (`TI`), a0 and chi-square. Then fits period, eccentricity and time of periastron freely (label "free P,e,tp and chi"). This tests whether the catalogue orbit comes out again. Line 4.
3. C: repeats the fit with the period held exactly at 477.31 d and at 504.82 d, the period of A (label "exact P"). This tests whether the period of A would do as well. Lines 5 and 6.
4. C: free fit with scan-angle terms added (second and third harmonics, label "with angle harmonics"), and free fits on the first and the second half in time (label "half"). This tests whether the scan direction or one stretch of time makes the orbit. Lines 7 to 9.
5. C: prints the five deepest minima of the periodogram from `check2/` (label "other local minima of original grid"). Lines 10 to 14.
6. A: the same as steps 2 and 3, with the inner 17.4 d orbit kept in the model. Lines 15 to 17.
7. Compares the transit times of C and A: how many transits of C have a transit of A within 5, 10 and 60 s, and whether field of view, CCD row and scan angle match (label "C vs A"). This shows that the two stars were measured almost at the same moments. Line 18.
8. Star D: takes the wobble of C as a fixed template and fits its size to the transits of D (label "D signed response to C"). If D mirrored or followed the wobble of C, this number would differ from zero. Line 19.
9. `blocks_on_grid`: sign flips for C by groups of transits (gap of 1 d and gap of 7 d), 499 sets each, every set searched on the same grid of trial orbits as the real data (labels "same-grid observed" and "wild residual sign by visit groups"). This tests whether noise can give the gain of the real orbit. Lines 20 to 22.

The other scripts of the folder import functions from this file.

**Outputs.** The printed report only, saved as `astrometry_out.txt`.

**In the paper.** Section 3.1, paragraph "A new fit": a free fit gives a period of 477.3 d. `astrometry_out.txt`, line 4, the first number after "free P,e,tp and chi" (477.299943). The same line gives a0 3.051 mas with the catalogue shape.

The other lines support Section 3.1 and are not quoted:

- Lines 1 to 3: C 93 transits used and 27 held, D 92 and 27, A 108 and 12.
- Line 6: with the period held at 504.82 d the chi-square of C is 286.8, against 81.9 at 477.31 d (line 5).
- Line 7: with scan-angle terms the period is 475.98 d and the chi-square 74.3. Lines 8 and 9: the halves give 460.4 d and 492.9 d.
- Line 15: A has a0 4.033 mas and a free period of 505.007 d. Lines 16 and 17: chi-square 6628 with the period of C against 95.1 with its own.
- Line 18: 85 of the 93 transits of C have a transit of A within 10 s, the largest gap being 5.45 s.
- Line 19: the response of D to the wobble of C is 0.089 ± 0.132, zero within its error.
- Lines 20 to 22: observed gain 985.5. None of the 499 sign-flip sets reaches it, with 34 groups or with 33 groups.

Line 19 ends with "flux ratio 8.79". It is computed from two magnitudes written in the script, 15.55 and 13.19. The script does not say where they come from.

**Run.** From the package root: `cd recheck && python astrometry.py > astrometry_out.txt`

**Time.** about 3 minutes (190 s)

### `velocity_a.py`

**Question.** Do the radial velocities of the close pair Aa1 and Aa2 show the outer 505 d orbit of A, and how much do its amplitude and phase depend on the way the velocities are selected and weighted?

**Inputs.** `check3/data/rvs_A_double.csv` (23 transits with two sets of lines, two velocities each) and `check3/data/rvs_A_single.csv` (11 transits with one blended line). The Gaia orbits of A are written in the script. The functions `groups` and the constant `EPOCH` come from `astrometry.py`.

**Steps.**

1. Model: a mean velocity, the inner 17.4 d orbit for each of the two lines, an amplitude for the blended line, and the outer orbit with the catalogue shape. The script fits the amplitude K of the outer orbit together with the extra noise (function `fit_model`).
2. Does this in four variants, each with and without the outer orbit: `grid-geometry` (the Gaia covariance of the two lines is ignored and the noise of the blended lines is at least 0.2 km/s), `fixed-inner` (inner orbit held), `free-inner` (inner orbit fitted) and `correlated pairs` (inner orbit fitted, plus a noise term shared by the two lines of one transit). This tests whether the outer orbit improves the fit under each assumption. Lines 1 to 6.
3. Lets the time of periastron of the outer orbit go free and prints the best value, K and the improvement (label "periastron profiled best tp K, 2delta"). This tests whether the velocities prefer the phase of the astrometric orbit. Then prints the intervals of K at two levels (label "profile K interval"). Lines 7 to 12.
4. Fits separate amplitudes for the blended-line and the two-line velocities (label "separate amplitudes"). Lines 13 and 14.
5. Fits K on simpler selections: the midpoints of the two lines, which do not depend on which line is which (labels "centres independent of labels", "centres with inner term"), the 11 blended lines alone ("11 mixed"), the 23 two-line transits with the velocity Gaia extracted as for a single star ("23 same transits extracted as single"), and all 34 together ("34 one-template"). This tests how much K depends on the choice of data. Lines 15 to 19.
6. `window`, first part: scans 3000 periods from 40 to 2500 d with sinusoids, with the inner orbit and the noise held (label "period scan"). Lines 20 to 26.
7. `window`, second part: puts a noiseless 505 d orbit on the same dates and scans it in the same way (label "injected noiseless eccentric outer"). This shows which other peaks the observing dates alone produce. Lines 27 to 34.
8. `window`, third part: 5000 noise sets of each of three kinds, normal noise and sign flips by groups with a gap of 1 d and of 7 d (label "period null"). Lines 35 to 37.
9. Fits once more with separate zero points for the two kinds of velocities (label "separate zero points"). Line 38.

**Outputs.** The printed report only, saved as `velocity_a_out.txt`. How to read lines 1 to 6 (lines 4 to 6 are one record that wraps): after the label come two numbers in brackets, `gamma` and K, then their two errors, then `2dlogL`. The lists after that are, in order: the fitted noise terms (two-line velocities, blended lines, then for `correlated pairs` the shared term, and for the two variants with a fitted inner orbit four search values of that orbit), and the inner orbit used (period, eccentricity, argument of periastron, time of periastron). Three more lists follow for the fit without the outer orbit: its coefficients (mean velocity, the two inner amplitudes, the blended-line amplitude), its noise terms and its inner orbit.

**In the paper.**

- Section 3.1, "Velocities": the best phase in the velocities is 35 to 38 d later than the astrometric one. Lines 7 and 10: best time of periastron 14.1 d and 10.3 d, against -24.2 d in the Gaia orbit. The improvement is 2.2 and 1.3, too small to tell the shift from zero.
- Section 3.1, "Velocities": the amplitude runs from 1.4 to 6.8 km/s. Line 18 (K = -1.38) and line 16 (K = -6.75).
- Section 3.1, "Velocities": the sinusoid scan is strongest at 500 d, next at 53 d. Lines 20 and 21 (500.16 d with 48.54, 52.63 d with 41.87).
- Section 3.1, "Velocities": a noiseless 505 d orbit on the same dates also gives a peak near 53 d. Lines 27 to 29 (495.36 d set to 1, 46.17 d at 0.76, 52.63 d at 0.66).
- Section 3.2, "Motion along the line of sight": mean velocity of A 14.4 km/s with the orbits fitted. Lines 1 to 4, `gamma` from 14.36 to 14.41.

Not quoted: K of the four variants runs from -2.96 to -3.30 km/s (lines 1 to 4). The noise tests give 0, 40 and 47 of 5000 sets as strong as the real scan (lines 35 to 37).

Two things the script does not explain. It holds two inner orbits, `IN0` (the Gaia spectroscopic orbit) and `AUTHOR` (slightly different values, the default of the fits), and does not say where `AUTHOR` comes from. The period scan holds the noise at 3.25 km/s for the two-line velocities and 1.0 km/s for the blended lines, also without a stated source. The name `grid-geometry` is not explained either.

**Run.** From the package root: `cd recheck && python velocity_a.py > velocity_a_out.txt`

**Time.** 64 seconds

### `velocity_c.py`

**Question.** Do the radial velocities of C follow the 477 d orbit when its period, shape and phase are taken from the Gaia catalogue and only the amplitude and the mean velocity are fitted?

**Inputs.** `check2/data/rvs_C.csv` (43 valid velocities), `recheck/nss_multiple_orbits.csv` (orbit of C, its errors and correlations) and `check2/data/ast_C.csv` (scan angles). Functions come from `astrometry.py` and `velocity_a.py`.

**Steps.**

1. Prints three plain means of the velocities (label "ordinary weighted mean, unweighted mean, median"). Line 1.
2. Fits the mean velocity, K and the extra noise with the orbit shape held (label "profile jitter fitted gamma K"). This is the main fit. Line 2.
3. Repeats the fit at three set values of the extra noise: 0, the fitted value and 2.64 km/s (label "jitter"). This shows how the result depends on the noise assumed. Lines 3 to 5.
4. Adds terms tied to the scan angle (first and second harmonics) for the 41 velocities whose transit is in the astrometry file (label "angle matched n"). This tests whether the scan direction makes the signal. Line 6.
5. Repeats the fit without the velocities that have bit 56 set in `radial_velocity_status` (label "exclude bit56") and on the two halves in time ("two clock halves"). Lines 7 to 9.
6. Scans 6000 periods from 20 to 2000 d with sinusoids in the data, in the residuals after the orbit and in the model itself (label "fixed weights peaks data,post,model"). Each triple is the best period, its strength and the strength at 85 d. Then prints the strength at 85 d and the strongest residual peak when the orbit is fitted again at every trial period (label "at 85, joint improvement"). Lines 10 and 11.
7. Sign flips for the strongest residual peak, 2000 sets, once with every velocity on its own and once by groups taken within a day (label "largest residual peak same-grid wild"). This tests whether a second period stands out from noise. Lines 12 and 13.
8. Sign flips for the 477 d orbit itself: starting from a constant velocity, 20 000 sets with the signs flipped by groups taken within a day, counting how often the fixed orbit shape matches as well as in the real data (label "fixed 477 template null block"). Line 14.
9. Prints the correlations between period, eccentricity, argument of periastron and time of periastron from the Gaia catalogue (label "corr(P,e,omega,T)"). Lines 15 to 18.
10. Predicts the velocity at the date of the GALAH spectrum of 2014, with the orbit values drawn within their errors, without and with these correlations (labels "GALAH central" and "GALAH model velocity"). Lines 19 to 21.

**Outputs.** The printed report only, saved as `velocity_c_out.txt`.

**In the paper.**

- Section 3.1, "Velocities": K = 5.3 ± 0.9 km/s with the extra scatter fitted. Line 2: `gamma` 16.75, K -5.311, errors 0.637 and 0.915, extra noise 2.52 km/s.
- Figure 3 and Section 3.1: with no extra scatter K = -5.238 ± 0.645. Line 3.
- Section 3.1, "Velocities": 28 of 20 000 sign-flip trials as strong, 21 groups. Line 14 ("28 20000 21").
- Section 3.1, "Velocities": the sinusoid scan of the data peaks at 497.9 d. Line 10, first triple. The paper quotes the search with eccentric orbits (492 d) from `orbits_extra/out/e2_rv.txt`.
- Section 3.2, "Motion along the line of sight": 16.7 km/s for the blended spectrum of C and D. Line 3, `gamma` 16.69.

Not quoted: with scan-angle terms K = -5.11 ± 0.99 (line 6). The strongest residual peak is at 77.4 d (line 10) and is matched in 622 and 464 of 2000 sign-flip sets (lines 12 and 13). The GALAH prediction is 17.10 km/s (line 19), with a 95 % range of 15.3 to 18.8 km/s with correlations (line 21) and 12.1 to 20.2 km/s without (line 20). The GALAH comparison is not used in the paper.

**Run.** From the package root: `cd recheck && python velocity_c.py > velocity_c_out.txt`

**Time.** 12 seconds

### `period_controls.py`

**Question.** Does the peak near 500 d in the velocities of A depend on the inner orbit and the noise that are assumed, and are the peaks near 500, 53 and 46 d echoes of one another?

**Inputs.** The velocities of A as loaded by `velocity_a.py` (`check3/data/rvs_A_double.csv`, `check3/data/rvs_A_single.csv`). No file of its own.

**Steps.**

1. Builds a grid of 3000 periods from 40 to 2500 d.
2. For each of six settings of inner orbit and noise, removes the model without an outer orbit, scans with sinusoids and prints the four strongest peaks (period and strength) and the strength near 505 d. The settings are labelled "published", "Gaia inner only", "inner from null, published weights", "inner and weights from null", "measured jitter at fitted orbit" and "both equal jitter". This tests whether the ranking of the periods survives other assumptions.
3. For the first setting only: takes the best sinusoid at each of the three strongest peaks, puts it on the same dates without noise and prints its response at 500, 52.63 and 46.1 d relative to its strongest response (label "injected best fitting sinusoid"). This tests whether one real period would produce the other two peaks.

**Outputs.** The printed report only, saved as `period_controls_out.txt`. Each setting takes four lines. The first setting is followed by the three lines of step 3.

**In the paper.** Section 3.1, "Velocities": the sinusoid scan has its strongest peak at 500 d and the next at 53 d. Lines 1 and 2 (500.16 d with 48.54, 52.63 d with 41.87).

Not quoted: the period near 500 d comes first in all six settings (500.16, 505.01, 499.47, 498.1, 496.04 and 498.78 d, lines 1, 8, 12, 16, 20 and 24). The second is 52.6 d in four settings and 46 d in the last two. A sinusoid of 500 d gives a response of 0.453 at 52.63 d and 0.604 at 46.1 d (line 5), and sinusoids of 52.63 d and 46.1 d give 0.50 to 0.59 at 500 d (lines 6 and 7). With these observing dates the three periods are tied to one another.

The script does not say where the inner-orbit and noise values of the six settings come from, or what "published" refers to. The first setting uses the inner orbit `AUTHOR` of `velocity_a.py`.

**Run.** From the package root: `cd recheck && python period_controls.py > period_controls_out.txt`

**Time.** 2 seconds

### `parallax_scan_terms.py`

**Question.** Does the parallax of C, and with it the distance, change when scan-angle terms are added to the fit?

**Inputs.** `check2/data/ast_C.csv`, read with the functions of `astrometry.py`. The orbit shapes are the best values printed in `astrometry_out.txt` (line 4 for the free fit, line 7 for the fit with scan-angle terms) and are written in the script.

**Steps.**

1. Fits the positions of C with the orbit shape of the free fit, without scan-angle terms.
2. Fits them with the catalogue orbit shape, without scan-angle terms.
3. Fits them with the second and third harmonics of the scan angle added, and the orbit shape found with these terms.
4. Prints for each case the parallax with its error, a0 and chi-square. The errors hold for the orbit shape kept fixed, as the header of the script says. The extra noise is 0.314 mas in all three.

**Outputs.** The printed report only, saved as `parallax_scan_terms_out.txt`, one line per case.

**In the paper.** Section 4, item 1: the parallax of C changes from 17.67 ± 0.10 mas to 17.28 ± 0.19 mas when the scan-angle terms are added. Line 1 (17.668 ± 0.100 mas, free-fit orbit) and line 3 (17.282 ± 0.191 mas, harmonics 2 and 3). Line 2, with the catalogue orbit, gives 17.657 ± 0.100 mas.

**Run.** From the package root, not from the folder: `python recheck/parallax_scan_terms.py > recheck/parallax_scan_terms_out.txt`

**Time.** 4 seconds
