# novelty/: what each Gaia release said about the four resolved stars

Gaia has published its catalogue several times: DR2, DR3 and now DR4. This folder puts into one table what each release said about the four resolved stars A, B, C and D of TYC 7188-1606-1, a candidate system of seven stars. The point is the distance: in the older releases the stars A and C seemed to lie at different distances, and in DR4, where their orbits are part of the solution, the distances agree. The table feeds Section 3.2 ("Do the two groups belong together?"), Section 4 ("What is still open") and the paper's table of Gaia DR4 data.

Words used on this page:

- parallax: the yearly apparent shift of a star, which gives its distance, in mas (milliarcseconds). Equal parallaxes mean equal distances.
- proper motion: the drift of a star across the sky, in mas/yr. The table has its two parts, μα* (east) and μδ (north).
- RUWE: a Gaia number that says how well a star fits the model of a single star. A value near 1 is a good fit.
- σ (sigma): how many times a difference is larger than its error.
- radial velocity (RV): speed along the line of sight, in km/s.
- `ipd_frac_multi_peak`: the share of the images of a star in which Gaia saw more than one peak, in per cent.

## Files

| File | What it is |
|---|---|
| [`scripts/compare_dr.py`](../novelty/scripts/compare_dr.py) | builds the comparison from the saved archive answers |
| `compare_dr.md` | output of the script: the tables and lists described below (42 lines) |
| `raw/gaia_dr2_gaia_source.csv` | Gaia DR2 catalogue rows of A, B and C (3 rows, 7 columns: source id, parallax, proper motion, radial velocity) |
| `raw/gaia_dr3_gaia_source.csv` | Gaia DR3 catalogue rows of A, B and C (3 rows, 27 columns) |
| `raw/gaia_dr4_gaia_source.csv` | Gaia DR4 catalogue rows of A, B, C and D (4 rows, 123 columns). The G magnitudes of the paper's table of Gaia DR4 data are in column `phot_g_mean_mag` |
| `raw/gaia_dr4_all_source_astrometry.csv` | Gaia DR4 single-star solutions of the four sources, without orbits (4 rows, 96 columns) |
| `raw/gaia_dr4_nss_resolved_pair.csv` | the two rows of the Gaia DR4 table `nss_resolved_pair`: the pair C with D and the pair A with B (2 rows, 91 columns) |

The five files in `raw/` are saved answers of the Gaia archive. No script in the repository writes them, and the queries that produced them are not stored in this folder. They fall under the ESA Gaia terms of use, see "Data and licences" in the [README](../README.md).

## Scripts

### `compare_dr.py`

**Question.** What did each Gaia release say about the four resolved stars (source id, parallax, proper motion, quality flags), and what changed in DR4?

**Inputs.** The five files in `raw/`. No network and no archive query. The source ids of each star in each release are written in the script. A missing file does not stop the script: its rows are then printed as "no row", or its block is left out.

**Steps.**

1. Looks up each star in each release by its source id. The ids differ between releases: A has one id in DR2 and another in DR3 and DR4, B keeps its id from DR2 to DR3 and gets a new one in DR4, C has a different id in each release, and D has no source at all in DR2 and DR3.
2. Main table: for every star and release it writes the source id, the parallax with its error, the proper motion, RUWE, the kind of astrometric solution and the multiplicity flags. For DR3 the flags are `non_single_star`, `ipd_frac_multi_peak`, `duplicated_source` and the radial velocity. For DR4 they are `ipd_frac_multi_peak` and the radial velocity with the table it comes from.
3. Parallax difference A minus C in each release, with the two errors added without correlations. This tests whether the two groups are at the same distance.
4. Proper-motion shift from DR3 to DR4 for A, B and C, in units of the DR3 error. This shows how much the motion changed between the releases.
5. The same parallax difference from the DR4 single-star solutions in `all_source_astrometry`, that is without the orbits. This tests whether the agreement in DR4 comes from the orbits.
6. Table of all DR4 solutions in `all_source_astrometry` for the four source ids, with the column `source_ids_sharing_transits`.
7. The two rows of `nss_resolved_pair`: every filled column whose name has `source_id`, `parallax`, `pmra`, `pmdec`, `solution_type` or `sep` in it.
8. Writes everything to `compare_dr.md` in the current folder and prints it.

**Outputs.** `novelty/compare_dr.md`, also printed. Its blocks, in order: the main table (lines 1 to 14), the parallax differences (lines 16 to 20), the proper-motion shifts (lines 22 to 26), the difference without orbits (line 28), the table of DR4 single-star solutions (lines 30 to 37) and the two resolved pairs (lines 39 to 42).

**In the paper.**

- Section 3.2, "Distance": the parallaxes of A and C differ by -0.01 ± 0.10 mas in DR4 and by 5 to 8 σ in DR2 and DR3. `compare_dr.md`, lines 18 to 20: DR2 +1.306 ± 0.279 mas (+4.7 σ), DR3 +2.112 ± 0.254 mas (+8.3 σ), DR4 -0.012 ± 0.103 mas (-0.1 σ).
- Section 3.2, "Motion along the line of sight": catalogue mean velocities 14.4 ± 0.4 and 15.0 ± 0.5 km/s. Line 5 (row A, DR4: RV 14.41 ± 0.41) and line 11 (row C, DR4: RV 14.99 ± 0.54).
- The paper's table of Gaia DR4 data, parallaxes: the DR4 rows, lines 5, 8, 11 and 14 (A 17.668 ± 0.031, B 17.732 ± 0.037, C 17.680 ± 0.098, D 17.657 ± 0.136 mas).
- Section 4, item 1: the parallaxes of the two resolved pairs, 18.12 ± 0.20 mas for A with B and 16.95 ± 0.23 mas for C with D. Lines 42 and 41 (18.121 ± 0.197 and 16.948 ± 0.227). The script lists the two values and does not print their difference. The 3.9 σ of the paper is 1.173 / 0.300, as the table in [paper_numbers.md](paper_numbers.md) states.
- Section 4, item 4: RUWE 2.76 for B (line 8) and 10.75 for D (line 14).

Not quoted in the paper: line 28. With the DR4 single-star solutions, which leave the orbits out, the difference A minus C is +0.697 ± 0.175 mas (+4.0 σ). The agreement in distance therefore depends on the astrometric model, which the paper says in Section 4, item 1. Lines 12 and 13 show that D is absent from DR2 and DR3.

**Run.** From the package root: `cd novelty && python scripts/compare_dr.py`

**Time.** under 1 second
