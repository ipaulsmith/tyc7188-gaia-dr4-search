# preprint/: the paper, its three figures, the stability limit and one table

This folder holds the paper itself and the five small scripts that draw its figures, compute the stability limit of Section 3.3 and print the rows of its table of 35 systems. The heavy computations are in the other folders. Here the scripts either use numbers typed into them (Gaia DR4 catalogue values) or read one data file.

The paper has two tables. The list of the 35 candidate systems with five or more stars comes first in the text, so [`tyc7188.pdf`](../preprint/tyc7188.pdf) prints it as Table 1 and the table of Gaia DR4 data for TYC 7188-1606-1 as Table 2. The scripts use the opposite numbers, which follow the labels in [`tyc7188.tex`](../preprint/tyc7188.tex) (`tab:2` for the list of 35, `tab:1` for the Gaia data). This page names each table by its content.

## Files

| File | What it is |
|---|---|
| [`tyc7188.pdf`](../preprint/tyc7188.pdf) | The paper, 7 pages. |
| [`tyc7188.tex`](../preprint/tyc7188.tex) | Source text of the paper (LaTeX, document class `aastex702`, bibliography style `aasjournalv7`). It includes `fig1.pdf`, `fig2.pdf` and `fig3.pdf`. The folder holds no build script for the PDF. |
| [`references.bib`](../preprint/references.bib) | Reference list of the paper, 11 entries. |
| [`fig1.py`](../preprint/fig1.py), [`fig2.py`](../preprint/fig2.py), [`fig3.py`](../preprint/fig3.py) | Scripts that draw Figures 1, 2 and 3. They need `matplotlib`; `fig3.py` also needs `numpy`. |
| `fig1.png`, `fig2.png`, `fig3.png` | The figures as images, 200 dots per inch. |
| `fig1.pdf`, `fig2.pdf`, `fig3.pdf` | The same figures as PDF, the files the paper includes. |
| [`stability.py`](../preprint/stability.py) | Script for the stability limit. Standard library only. |
| [`stability_out.txt`](../preprint/stability_out.txt) | The six lines that `stability.py` prints, saved. |
| [`table2.py`](../preprint/table2.py) | Script that prints the rows of the table of 35 systems. Standard library only. |

Figure files (`.png`, `.pdf`) carry a creation date and a library version inside, so a re-run gives the same picture but not the same bytes.

## Scripts

### `fig1.py`

**Question.** Where on the sky are the four resolved stars of the candidate system, and do the two groups move the same way?

**Inputs.** No files. The script holds, as typed numbers from Gaia DR4:

- position and proper motion (the drift of a star across the sky, in mas/yr, thousandths of an arcsecond per year) of A, B, C and D from `gaia_source`, in the table `S`;
- the proper motion of D relative to C from `nss_resolved_pair`, in `DC_PM`.

**Steps.**
1. `off()` turns the positions into offsets in arcsec (arcsecond, 1/3600 of a degree), east and north: B from A, C from A, D from C.
2. It computes the proper motion of the centre of mass of each group: for A+B the motion of A plus 0.17 of the difference B minus A, for C+D the motion of C plus 0.25 of `DC_PM`. The fractions 0.17 and 0.25 are typed in as ready numbers. The script does not say how they were obtained.
3. It prints two lines: the offsets and the two group motions.
4. Main panel: the two groups as two points, A at the origin, North up and East left. A dashed line joins them, with the label "114 arcsec, 6450 au" (au is the astronomical unit, the Earth-Sun distance). The label is typed in, not computed here. An arrow from each group shows its proper motion over 1000 years.
5. `zoom()` draws two small panels on the right: A with B (scale bar 1 arcsec = 57 au) and C with D (scale bar 0.2 arcsec = 11 au). The scale is 1000 / 17.668 au per arcsec, from the parallax (the yearly apparent shift of a star, which gives its distance) of A, 17.668 mas.
6. It saves the figure next to the script.

**Outputs.** `fig1.png` and `fig1.pdf`. The two printed lines are not saved to a file. With the numbers in the script they read:

- offsets B minus A 0.733 and 1.774 arcsec (east, north), C minus A 68.54 and 91.10 arcsec (114.0 arcsec in total), D minus C 0.429 and -0.038 arcsec;
- group motion A+B -100.94 and 32.50 mas/yr, C+D -100.56 and 32.14 mas/yr.

**In the paper.** Figure 1 (Section 3). Only the figure comes from this script, no number of the text. The same fractions 0.17 and 0.25 are used by `check_paper_numbers.py` for its note line on the velocity difference (see [paper_numbers.md](paper_numbers.md)).

**Run.** `python fig1.py`, from `preprint/`.

**Time.** 2 s

### `fig2.py`

**Question.** How are the seven stars of the candidate system arranged: which star or pair goes around which?

**Inputs.** No files. Periods and separations are typed into the script. Its header says they are the Gaia DR4 values of the paper's table of Gaia data for TYC 7188-1606-1.

**Steps.**
1. It places the seven stars of the candidate system in a row: Aa1, Aa2, Ab and B (blue, group A+B), then Ca, Cb and D (orange, group C+D).
2. It draws six open circles, one per pair, each joined by a bracket to its two members, in the style of the Multiple Star Catalog (Tokovinin 2018): Aa1 with Aa2, that pair with Ab, A with B, Ca with Cb, C with D, and the two groups at the top.
3. It writes next to each circle the orbital period or the separation on the sky: 17.4 d, 505 d, 1.9 arcsec (108 au), 477 d, 0.43 arcsec (24 au), and 114 arcsec (6450 au) for the two groups.
4. It saves the figure next to the script.

**Outputs.** `fig2.png` and `fig2.pdf`. Nothing is printed.

**In the paper.** Figure 2 (Section 3). The script computes no number.

**Run.** `python fig2.py`, from `preprint/`.

**Time.** 1 s

### `fig3.py`

**Question.** Do the radial velocities of star C follow the 477 d orbit that Gaia found from the positions of the star?

**Inputs.** [`check2/data/rvs_C.csv`](../check2/data/rvs_C.csv): the Gaia DR4 radial velocities (speed along the line of sight) of C, one row per measurement, 43 rows. The script keeps the rows with `rv_validity_flag` = `true`, which is all 43, and reads the columns `obs_time_rv`, `radial_velocity` and `radial_velocity_error`. The spectrum of C is blended with that of D, as the caption of the figure says.

The orbit of C from the Gaia DR4 catalogue is typed into the script: period 477.30875 d, eccentricity (how stretched the orbit is, 0 for a circle) 0.21220822, orientation angle 57.666378 degrees, and the time of periastron (closest approach of the two stars), 217.90197 d after the Gaia reference date J2017.5. The same values stand in [`recheck/nss_multiple_orbits.csv`](../recheck/nss_multiple_orbits.csv), row of source 5448465189517583360.

**Steps.**
1. It reads the file and keeps the valid rows.
2. `kep()` solves Kepler's equation (it gives the place of a star on its orbit at a given time) for each measurement, in 50 Newton steps, and returns the shape of the velocity curve for an amplitude of one. Period, eccentricity, orientation and time of periastron stay at the catalogue values.
3. It finds the two numbers that make chi-square (a measure of how badly a model misses the data) smallest: the mean velocity and the amplitude K with its sign. The errors are the Gaia errors as given, with no extra noise added.
4. It prints the number of measurements, the mean velocity (`gamma`), K with its error, and chi-square.
5. Top panel: the velocities against the orbital phase (the fraction of the period since periastron, from 0 to 1) and the fitted curve. Bottom panel: measured minus model.
6. It saves the figure next to the script.

**Outputs.** `fig3.png` and `fig3.pdf`, and one printed line, which is not saved to a file:

```text
N = 43, gamma = 16.69, K = -5.24 +- 0.64 km/s, chi2 = 83.9
```

The same fit is in two saved outputs: [`recheck/velocity_c_out.txt`](../recheck/velocity_c_out.txt), line 3 (mean velocity 16.690, K = -5.238, error 0.645, chi-square 83.93), and [`check2/check2_rv85_out.txt`](../check2/check2_rv85_out.txt), line 2 (K = -5.24).

**In the paper.** Figure 3 (Section 3.1) and the "43 epochs" of its caption. The amplitude quoted in the text of Section 3.1, 5.3 +- 0.9 km/s, comes from another fit, with extra noise fitted, in `recheck/velocity_c.py` (see [recheck.md](recheck.md)).

**Run.** `python fig3.py`, from `preprint/`.

**Time.** 2 s

### `stability.py`

**Question.** Is the 505 d orbit of Ab wide enough, compared with the 17.4 d orbit of the inner pair, for the triple star A to hold together?

**Inputs.** No files. Three Gaia DR4 values for source 5448465052078103040 are typed into the script: the outer period 504.8196 d and its eccentricity 0.44237 (how stretched the orbit is, 0 for a circle), and the inner period 17.43431 d. The header of the script names the tables `nss_multiple_orbits` and `nss_two_body_orbit` as their source.

**Steps.**
1. It divides the outer period by the inner one.
2. `limit(e, q)` gives the smallest period ratio that still counts as stable. It uses the criterion of Mardling and Aarseth (2001) in the form of Tokovinin (2018, equation 3), which is a limit on the ratio of the two orbit sizes, and turns it into a period ratio with Kepler's third law (the link between the size of an orbit, its period and the masses). Here `e` is the eccentricity of the outer orbit and `q` is the mass of the outer star divided by the mass of the inner pair. The criterion holds for two orbits in one plane.
3. It prints the limit for a circular outer orbit with `q` near 0.
4. It prints the limit for the catalogue eccentricity 0.442 and four trial values of `q`: 0, 0.25, 0.5 and 1.

**Outputs.** Six printed lines. [`stability_out.txt`](../preprint/stability_out.txt) holds the same six lines.

**In the paper.** Section 3.3: "ratio 29, limit 4.7, limit between 13 and 17".

- Observed period ratio 28.96 (`stability_out.txt`, line 1).
- Limit for a circular outer orbit 4.69 (line 2).
- Limit with the catalogue eccentricity: 16.7 for `q` = 0 (line 3), 15.3 (line 4), 14.2 (line 5) and 12.7 for `q` = 1 (line 6).

**Run.** `python stability.py`, from `preprint/`.

**Time.** < 1 s

### `table2.py`

**Question.** Which rows go into the paper's table of the 35 candidate systems with five or more stars?

**Inputs.** [`candidates_final.csv`](../candidates_final.csv) in the repository root. If that file is missing, the script reads `selection/out/candidates_final.csv`, which is the same list.

**Steps.**
1. It keeps the rows of central stars (`role` = `primary`) whose candidate system counts five or more stars (`n_bodies`): 35 rows.
2. For each it builds one cell group: number of stars, Gaia DR4 source id of the central star, parallax in mas with two decimals, G magnitude (brightness in the Gaia band) with one decimal.
3. It adds a footnote mark to the number of stars: `a` if the count without acceleration-only members (`n_bodies_without_acceleration`) is lower, `b` if the count without unreliable members (`n_bodies_after_cleaning`) is lower, `c` for source 1475763102349388032 (HIP 66514). A later mark replaces an earlier one.
4. It prints the rows in LaTeX form, two systems per row: 18 on the left and 17 on the right, so the last row has an empty right half.

**Outputs.** 18 printed lines. Nothing is written, and the lines are not saved to a file. All 18 lines stand unchanged in `tyc7188.tex`.

**In the paper.** The table of the 35 candidate systems with five or more stars (Section 2.4). The first row is TYC 7188-1606-1: 7 stars, source 5448465052078103040, parallax 17.67 mas, G = 10.1. Five systems carry the mark `a`, one the mark `b`, one the mark `c`.

**Run.** `python table2.py`, from `preprint/`.

**Time.** < 1 s

## Pictures of the README (`docs/img/`)

| File | What it is |
|---|---|
| `tyc7188-model-loop-dark.webp`, `tyc7188-model-loop-light.webp` | Moving model of the candidate system at the top of the README, an animated WebP of 30 s that repeats without a jump. The dark file has a transparent background for GitHub's dark theme; the light file shows the same model on a dark card for the light theme. A scheme: orbit sizes and speeds are not to scale. Solid lines are the three orbits measured by Gaia DR4; dashed and dotted lines are not measured and are drawn as circles. The grid sags under each star as a picture of the pull of gravity in the plane of the outer orbit. |
| `tyc7188-model-dark.png`, `tyc7188-model-light.png` | One still frame of the same model, for the dark and the light theme. |
| [`readme_figures.py`](img/readme_figures.py) | Script that draws Figures 1, 2 and 3 again in colours for GitHub's dark theme. |
| `fig1-dark.png`, `fig2-dark.png`, `fig3-dark.png` | Its output. The README shows them to readers who use the dark theme, and `preprint/fig1.png` to `fig3.png` to the others. |

### `readme_figures.py`

**Question.** How do the figures of the paper look on GitHub's dark page?

**Inputs.** [`fig1.py`](../preprint/fig1.py), [`fig2.py`](../preprint/fig2.py), [`fig3.py`](../preprint/fig3.py) and the data they read.

**Steps.**
1. It reads each of the three figure scripts as text.
2. It swaps the two colour constants of the script: `INK` (text and lines) becomes light, `SURF` (background) becomes the dark colour of GitHub's page. The plot area gets the same dark colour.
3. It sends the PNG to `docs/img/` and leaves out the PDF.
4. It runs the changed text. Nothing else changes: the data, the computation and the layout are those of the paper figures, and the files in `preprint/` are not touched.

**Outputs.** `docs/img/fig1-dark.png`, `fig2-dark.png`, `fig3-dark.png`. The figure scripts also print their own check lines.

**In the paper.** Nothing: these pictures are for the README only. `dr4-multiples reproduce` does not run this script.

**Run.** `python docs/img/readme_figures.py`, from the repository root.

**Time.** < 1 s
