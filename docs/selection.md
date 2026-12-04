# selection/: the search of the whole catalogue and the tests of that search

This folder answers the question of Section 2 of the paper ([`preprint/tyc7188.tex`](../preprint/tyc7188.tex), "How the search was done"): which Gaia DR4 stars with two orbits have wide companions, and how many stars does each group count? The search starts from the Gaia DR4 table `nss_multiple_orbits` (stars for which Gaia gives two orbits at once). Around each such star it takes every source within 10 000 au (au: astronomical unit, the Earth-Sun distance) and keeps those that share its parallax (the yearly apparent shift of a star, which gives its distance; unit mas, a thousandth of an arcsecond) and its proper motion (the drift of a star across the sky, in mas/yr). It then counts the stars of each group and tests how often the same rule accepts a neighbour by chance. The result is the list of 244 candidate systems of four or more stars. The list is an automatic selection: only the two top systems were checked one by one.

Words used on this page: a "central star" is a star of the searched sample, a "neighbour" is any other source in the cone (the small circle on the sky around a central star), a "companion" is a neighbour that passes the pair rule. In the code and in the output files the central stars are called `primaries` and the stars counted in a group are called `bodies`.

In file names such as `t3_bound_elbadry.csv` the word "bound" means "passes the pair rule". It does not mean that the pair is shown to be bound.

## Files

| File | What it is |
|---|---|
| [`run_all.sh`](../selection/run_all.sh) | runs the eleven steps in order and rewrites `SHA256SUMS` |
| [`crit.py`](../selection/crit.py) | helper: the pair rule, in two variants |
| [`gtap.py`](../selection/gtap.py) | helper: reader of the Gaia archive that saves every answer |
| [`s1_records.py`](../selection/s1_records.py) | step 1: the starting list of central stars |
| [`s2_neighbours.py`](../selection/s2_neighbours.py) | step 2: all sources within 10 000 au of each central star |
| [`s3_select.py`](../selection/s3_select.py) | step 3: the pair rule applied to every neighbour |
| [`s4_nss.py`](../selection/s4_nss.py) | step 4a: what Gaia knows about each star of the accepted pairs |
| [`s4_count.py`](../selection/s4_count.py) | step 4b: number of stars in each group |
| [`s5_fields.py`](../selection/s5_fields.py) | step 5a: star fields for the chance test |
| [`s5_shift.py`](../selection/s5_shift.py) | step 5b: the chance test with shifted places |
| [`s6_inject.py`](../selection/s6_inject.py) | step 6: test with artificial companions |
| [`s7_tyc_field.py`](../selection/s7_tyc_field.py) | step 7: chance test for TYC 7188-1606-1 alone |
| [`s8_hip66514.py`](../selection/s8_hip66514.py) | step 8: the known test case HIP 66514 |
| [`s9_candidates.py`](../selection/s9_candidates.py) | step 9: the final list of candidate systems |
| [`PREREG.md`](../selection/PREREG.md), [`PREREG.sha256.txt`](../selection/PREREG.sha256.txt), [`PREREG_EN_SUMMARY.md`](../selection/PREREG_EN_SUMMARY.md) | the design of the tests of steps 5 to 7, written down before their first runs (see "Pre-registration files") |
| [`SHA256SUMS`](../selection/SHA256SUMS) | SHA-256 fingerprints of the files of this folder (see "Checksums") |
| `out/` | results: tables `t1` to `t7`, the candidate list, summaries, logs, the query log |
| `raw/` | saved answers of the Gaia archive |

## What `out/` holds

Every step writes its tables and one summary into `out/`. `run_all.sh` also saves what each step prints as `out/log_<step>.txt`.

| File | Rows | Written by |
|---|---|---|
| `t1_records.csv` | 2333, one per record of `nss_multiple_orbits`, with its fate | `s1_records.py` |
| `t1_primaries.csv` | 2077 central stars | `s1_records.py` |
| `t2_cone_sources.csv` | 111 626 neighbours (about 24 MB) | `s2_neighbours.py` |
| `t3_pairs_all.csv` | 111 626 pairs with the result of both rule variants (about 21 MB) | `s3_select.py` |
| `t3_bound_elbadry.csv`, `t3_bound_plan.csv` | 252 and 253 accepted pairs | `s3_select.py` |
| `t3_fate_elbadry.json`, `t3_fate_plan.json` | 2077 entries: what happened to each central star | `s3_select.py` |
| `t4_info.json` | 498 stars: their rows in the Gaia tables of multiple stars | `s4_nss.py` |
| `t4_systems_<variant>_<mode>.csv` (8 files) | 244 groups (`elbadry`) or 245 (`plan`) | `s4_count.py` |
| `t5_cones.csv` | 2683 look-alike stars in the 17 cones of each central star | `s5_fields.py` |
| `t5_chance.csv` | 5 chance companions | `s5_shift.py` |
| `t6_inject.csv` | 39 294 artificial companions | `s6_inject.py` |
| `t7_carina_near_comoving.csv` | 2 stars | `s7_tyc_field.py` |
| `candidates_final.csv` | 501 members of the 244 candidate systems | `s9_candidates.py` |
| `s1_summary.json` to `s9_summary.json`, `s5_fields_summary.json` | the numbers of each step; the paper numbers are read from these | each step |
| `log_<step>.txt` (11 files) | printed output of each step | `run_all.sh` |
| `queries.jsonl` | 862 lines, one per real query to the archive | `gtap.py` |

The keys of the summaries are English. The line numbers quoted below count lines of these files as they are written with `indent=1`.

## What `raw/` holds

`raw/` holds the saved answers of the Gaia archive (the ESA server that answers queries written in ADQL, a dialect of SQL). With these files the whole search re-runs with no network.

- **Cache key.** `gtap.py` takes the exact text of a query, computes its SHA-256 (a fingerprint of the text) and saves the answer as `raw/<tag>_<first 16 hex digits of the fingerprint>.csv`. The tag is a short label given by the calling script, for example `s2_cone`. One changed character in the query text gives another file name.
- **A normal run.** If the file exists, the script reads it, sends nothing and adds nothing to `out/queries.jsonl`. If it does not exist, the script asks the archive, saves the answer and adds one line to `out/queries.jsonl`.
- **`GAIA_FRESH=1`.** With this environment variable set (for example `GAIA_FRESH=1 python s1_records.py`) every query goes to the archive even when its answer is saved. The saved file is overwritten and a new line is added to `out/queries.jsonl`.
- **`bash run_all.sh --fresh`.** Deletes `raw/` and `out/` first, so every query is asked again and every table is rebuilt. This also deletes `out/queries.jsonl`, the log of the original queries, so use it only in a copy of the package.

The folder has 862 files (24 MB), one for each line of `out/queries.jsonl`. Some of them answer queries of the first pass, whose text changed when the main rule variant changed, and the present scripts do not read them: 4 of the 10 `s9_src` files and one of the two files of each `s5_nss_*` tag. The folder can be dropped; the scripts then ask the archive again.

## Two variants of the pair rule

`crit.py` holds the pair rule in two variants, and `out/` keeps the results of both.

- `elbadry`: the rule of El-Badry, Rix and Heintz (2021). This is the main variant (`MAIN = "elbadry"` in `crit.py`) and the one used in the paper.
- `plan`: the rule of the first pass of this search. It tests the quality of the neighbour only and uses a looser error term in the motion test. It keeps 253 pairs around 245 central stars, one pair more than `elbadry`.

## Four counting modes

`s4_count.py` counts the stars of each group in four modes. The paper uses variant `elbadry` with mode `dedup`.

- `old`: one group per central star. A star can sit in two groups.
- `dedup`: groups that share a star are joined, so each star is counted once.
- `noacc`: as `dedup`, but an acceleration solution alone (Gaia sees the path of the star bend, with no orbit fitted) adds no star.
- `strict`: as `noacc`, and a central star whose only two-orbit solutions are of type `OrbitalAlternativeMultiple` outside the Gaia `strict_sample` (a flag in a Gaia validation table for the two-orbit solutions that pass stricter criteria) counts as two stars, not three.

## Pre-registration files

- `PREREG.md`: the design of the chance tests and of the test with artificial companions (steps 5, 6 and 7), written down before the first runs of `s5_shift.py`, `s6_inject.py` and `s7_tyc_field.py`. The text is in Russian and is kept unedited.
- `PREREG.sha256.txt`: the UTC time at which `PREREG.md` was recorded, and its SHA-256.
- `PREREG_EN_SUMMARY.md`: an English summary written afterwards. If the two differ, `PREREG.md` is the record.

These three files and `out/queries.jsonl` (which gives the time of every real query) are evidence files and are not to be edited.

Three points from the summary matter for a reader of this page. `PREREG.md` names `plan` as the main variant and `elbadry` as the additional one; the switch to `elbadry` came after the first runs, and all three tests were run again with it. The scale of 6450 au, the threshold of three or more stars, the modes `noacc` and `strict` and the variant `elbadry` were chosen after the top candidate was known. Whether the 10 000 au radius, the three solution types and the parallax limit of 1 mas were fixed before that cannot be shown from the files.

## Checksums

`selection/SHA256SUMS` is written by the last line of `run_all.sh`. It lists the SHA-256 of every `*.py` file, `run_all.sh`, `PREREG.md`, `PREREG.sha256.txt` and every file in `raw/` and `out/`. To check the folder: `cd selection && shasum -a 256 -c SHA256SUMS`. Each run of `run_all.sh` rewrites this file, so after a re-run it describes the re-run. The `SHA256SUMS` in the package root covers the whole package, this folder included.

## Scripts

Each step reads the outputs of the steps before it. The order below is the order of `run_all.sh`, with the two helpers first.

### `crit.py`

**Question.** Do two Gaia sources have the same distance and the same motion on the sky, within their errors, so that they can be one wide pair?

**Inputs.** No files. The function `check(a, b, sep, variant, pmcoef)` gets two rows of `gaia_source` (`a` is the central star, `b` is the neighbour) and their separation in arcsec.

**Steps.**
1. Missing data. A neighbour without parallax, parallax error or proper motion is rejected ("neighbour has no parallax or proper motion"). So is a central star without parallax or proper motion.
2. A central star with a parallax of 1 mas or less is rejected. This matters only for the reverse check of step 3, where the two stars change places.
3. Quality. Variant `elbadry`: both stars need a parallax above 1 mas, a parallax more than 5 times its error, a parallax error below 2 mas and a G magnitude (the brightness in the broad Gaia band). Variant `plan`: only the neighbour is tested, with a parallax at least 5 times its error and an error of at most 2 mas.
4. Distance. The two parallaxes must agree within 3 times their combined error, or within 6 times for pairs closer than 4 arcsec.
5. Motion. The difference of the two proper motions, `dmu`, must not exceed `lim = pmcoef * 0.44 * parallax^1.5 / sqrt(sep) + 2 * sigma` (mas/yr; the parallax is that of the central star). The first term is the largest difference that a bound orbit allows. In `elbadry`, `sigma` is the error of the difference along its own direction (equation 5 of El-Badry et al.). In `plan`, `sigma` is the square root of the sum of the squares of all four proper-motion errors, which is larger.
6. The function returns four values: passed or not, the reason of the rejection as text, `dmu` and `lim`.

The default of the argument `variant` is `plan`; the scripts of this folder always pass the variant themselves. `pmcoef` scales the 0.44 term and is used only by the stability check of `s5_shift.py`.

**Outputs.** None.

**In the paper.** These are the three conditions of Section 2.2 ("Finding neighbours"). The module gives no number by itself: the numbers 252 and 244 appear when `s3_select.py` applies the rule.

**Run.** Not run on its own; imported by `s3_select.py`, `s5_shift.py`, `s6_inject.py`, `s7_tyc_field.py` and `s9_candidates.py`.

**Time.** Not run on its own.

### `gtap.py`

**Question.** What does the Gaia archive answer to this ADQL query, and how is every answer kept?

**Inputs.** The text of a query and a short tag. Saved answers in `raw/`. The archive address is `https://gea.esac.esa.int/tap-server/tap/sync` (TAP is the standard web interface of astronomical archives). Access is anonymous and read only. The archive limits such access to 60 s and 50 000 rows per query (comment at lines 26 to 28).

**Steps.**
1. `tap(q, tag)` computes the SHA-256 of the query text and builds the file name `raw/<tag>_<first 16 hex digits>.csv`.
2. If the file exists and `GAIA_FRESH` is not `1`, it reads the file.
3. Otherwise `_fetch` sends the query, up to 5 times (the callers in steps 2 and 5a lower this to 2), with a pause of 5, 10, 15 s and so on between tries. An empty answer, or one that starts with `<` (an error page), stops the script. A good answer is saved to `raw/`.
4. The answer is read as a table. The function stops with an error if the table has 50 000 rows or more (it may be cut off) or if a column that the caller expects is missing.
5. For an answer that came from the archive, one line goes to `out/queries.jsonl` with the keys `utc`, `tag`, `src`, `rows`, `file`, `sha256` (of the answer) and `query`. Answers read from `raw/` are not logged, so a re-run from the saved answers leaves the log as it is.
6. `tap_many(jobs)` runs up to 4 queries at the same time and returns the results in the order of the jobs. A failed query comes back as the error itself, so the caller decides what to do with it.
7. `fnum` turns a text field into a number and an empty field into `None`.

**Outputs.** Files in `raw/` and lines in `out/queries.jsonl`. Both folders are created when the module is imported, if they are missing.

**In the paper.** No number. `out/queries.jsonl` is the record of what was asked, and when.

**Run.** Not run on its own; imported by all the `s*` scripts.

**Time.** Not run on its own.

### `run_all.sh`

**Question.** How is the whole search, with its tests, repeated with one command?

**Inputs.** The eleven step scripts and the folder `raw/`.

**Steps.**
1. Goes to the folder of the script. Takes the interpreter from the variable `PY` (default `python3`).
2. With the argument `--fresh`, deletes `raw/` and `out/`.
3. Runs, in this order: `s1_records`, `s2_neighbours`, `s3_select`, `s4_nss`, `s4_count`, `s5_fields`, `s5_shift`, `s6_inject`, `s7_tyc_field`, `s8_hip66514`, `s9_candidates`. Each step runs at lowered priority (`nice -n 10`), and everything it prints goes to `out/log_<step>.txt`.
4. If a step fails, prints `error in <step>, see out/log_<step>.txt` and stops.
5. Rewrites `SHA256SUMS` and prints `done: out/*_summary.json, SHA256SUMS`.

**Outputs.** All files of `out/` (in place, over the existing ones) and `selection/SHA256SUMS`.

**In the paper.** No number of its own; it runs the steps that give the numbers of Section 2.

**Run.** `cd selection && bash run_all.sh`. Another interpreter: `PY=<interpreter> bash run_all.sh`. From the archive, not from the saved answers: `bash run_all.sh --fresh` (needs the network; 1 to 2 hours by the comment at the top of the script). For the package versions see the note under `s7_tyc_field.py`.

**Time.** about 3 minutes (178 s)

### `s1_records.py`

**Question.** Which Gaia DR4 sources have two orbits in one record, and which of them are close enough to be searched for wide companions?

**Inputs.** Gaia archive tables `gaiadr4.nss_multiple_orbits` and `gaiadr4.gaia_source` (query tags `s1_count`, `s1_records`, `s1_source`).

**Steps.**
1. Block 1a: asks the archive to count the records of the three solution types `OrbitalAlternativeMultiple`, `SB1SB1` and `SB2SB1`.
2. Block 1b: fetches these records and stops if their number differs from the count.
3. Block 1c: fetches position, parallax, proper motion, brightness and radial velocity (speed along the line of sight) of their sources from `gaia_source`, 100 sources per query.
4. Gives every source a fate: "no row in gaia_source", "no parallax", "parallax <= 1 mas" or "central star of the search". The limit of 1 mas (a distance of 1000 parsec) is there because farther away 10 000 au is less than 10 arcsec on the sky.

**Outputs.** `out/t1_records.csv` (columns `source_id`, `solution_type`, `period`, `period2`, `significance`, `flags`, `n_records`, `fate`), `out/t1_primaries.csv` (the `gaia_source` columns of the central stars and `types`), `out/s1_summary.json`.

**In the paper.** Section 2.1: 1065 + 1028 + 240 = 2333 records for 2258 different stars, of which 2077 are central stars. In `out/s1_summary.json`: line 2 (`records_archive_count` 2333), lines 4 to 6 (`records_by_type`), line 9 (`unique_sources` 2258), line 21 (`primaries` 2077). Not in the paper: 75 sources have two records (line 10); 160 sources are dropped for a parallax of 1 mas or less, 20 for no parallax and 1 for no row in `gaia_source` (lines 17 to 19).

**Run.** `python s1_records.py` from `selection/`.

**Time.** under 1 second

### `s2_neighbours.py`

**Question.** Which Gaia DR4 sources lie within 10 000 au of each central star?

**Inputs.** `out/t1_primaries.csv`; archive table `gaiadr4.gaia_source` (tags `s2_cone` and `s2_cone_count`).

**Steps.**
1. For each central star sets the cone radius to `10 * parallax` arcsec, which is 10 000 au at its distance.
2. `run_cones` asks the archive for all sources in the cones, 20 cones per query, with no filter on parallax or motion.
3. For each batch a second query asks only for the number of rows, and the two numbers must agree.
4. A batch with an error or with a wrong number of rows is split in two and asked again. A single cone that still fails is written to `errors`.
5. Each returned source is given to the cones in which it lies (`angsep` computes the angle between two points on the sky). The central star itself is left out of the table.

**Outputs.** `out/t2_cone_sources.csv` (`a_id` of the central star, the `gaia_source` columns of the neighbour with the prefix `b_`, `sep` in arcsec), `out/s2_summary.json`.

**In the paper.** Section 2.2: 111 626 sources within 10 000 au. `out/s2_summary.json`, line 8 (`other_sources_total`). Not in the paper: all 2077 cones were answered and none failed (lines 3 and 4), every central star was found in its own cone (line 6), and 1894 cones hold at least one other source (line 7).

**Run.** `python s2_neighbours.py` from `selection/`. Later steps import `angsep` and `COLS` from this module.

**Time.** 13 seconds

### `s3_select.py`

**Question.** Which of the 111 626 neighbours share the distance and the motion of their central star?

**Inputs.** `out/t1_primaries.csv`, `out/t2_cone_sources.csv`, `out/s2_summary.json` (for the list of failed cones); the rule in `crit.py`.

**Steps.**
1. For every pair (central star, neighbour) applies the pair rule in both variants, `plan` and `elbadry`, and keeps the result, the reason of a rejection, `dmu` and `lim`.
2. Reverse check: applies the rule again with the two stars in each other's place.
3. Writes all pairs, and for each variant the accepted pairs.
4. Gives every central star a fate: "query failed", "no other source in the cone", "has a companion", or "all neighbours rejected; the one that got furthest failed at: ..." with the last test that its best neighbour reached.
5. Compares the two variants pair by pair (key `compare`).

**Outputs.** `out/t3_pairs_all.csv` (columns `a_id`, `b_id`, `sep_arcsec`, `sep_au`, `b_G`, and for each variant `_ok`, `_why`, `_dmu`, `_lim`, `_reverse_ok`), `out/t3_bound_elbadry.csv`, `out/t3_bound_plan.csv`, `out/t3_fate_elbadry.json`, `out/t3_fate_plan.json`, `out/s3_summary.json`.

**In the paper.** Section 2.2: 252 pairs around 244 central stars; the first pass kept one more pair. `out/s3_summary.json`: line 50 (`elbadry`, `bound_pairs` 252), line 51 (`primaries_with_companion` 244), line 21 (`plan`, `bound_pairs` 253), lines 62 to 67 (the one pair that only `plan` accepts). Not in the paper: the reasons of rejection in lines 44 to 48 (99 207 pairs fail the parallax quality, 6899 have no parallax or proper motion, 5152 fail the parallax match, 116 fail the motion match); 237 central stars have one companion, 6 have two and 1 has three (lines 53 to 55); one accepted pair fails the reverse check (line 57).

**Run.** `python s3_select.py` from `selection/`. No network needed.

**Time.** 7 seconds

### `s4_nss.py`

**Question.** Which stars of the accepted pairs have an orbit, an acceleration solution, an eclipsing-binary record (two stars that pass in front of each other) or a resolved-pair record (two close stars that Gaia measured as a pair) in Gaia DR4?

**Inputs.** `out/t3_bound_plan.csv`, `out/t3_bound_elbadry.csv`; archive tables `nss_two_body_orbit`, `nss_multiple_orbits`, `nss_acceleration_astro`, `vari_eclipsing_binary`, `nss_resolved_pair` and `nss_orbital_alternative_validation_criteria_k2_a0` (the table with the flag `strict_sample`), all in `gaiadr4`. Query tags `s4_two`, `s4_multi`, `s4_acc`, `s4_ecl`, `s4_rp`, `s4_rp_as_secondary`, `s4_strict`.

**Steps.**
1. Collects every star that appears in an accepted pair of either variant: 498 stars.
2. Sends seven queries for each batch of 100 stars, one per table; `nss_resolved_pair` is asked twice, once for the star as the first member of a pair and once as the second.
3. Stores all returned rows by star and by query key.

**Outputs.** `out/t4_info.json`. The script prints one line with the number of stars found in each table.

**In the paper.** Not used in the paper directly; it is the input of the star count. `out/log_s4_nss.txt`, line 1: 498 stars, of which 153 have a single orbit, 249 a record in `nss_multiple_orbits`, 11 an acceleration solution, 10 an eclipsing-binary record, 72 and 68 a resolved-pair record (as first and as second member), 152 a row in the strict-sample table.

**Run.** `python s4_nss.py` from `selection/`.

**Time.** under 1 second

### `s4_count.py`

**Question.** How many stars are there in each candidate system, from the Gaia DR4 records of its members?

**Inputs.** `out/t3_bound_plan.csv`, `out/t3_bound_elbadry.csv`, `out/t4_info.json`.

**Steps.**
1. `bodies(source, mode)` counts one member. Two orbits of one of the three wanted types: 3 stars. Otherwise any other orbit, an eclipsing-binary record or an acceleration solution: 2 stars. Otherwise 1. It also returns the resolved-pair partners of the member and the reason of the count as text. Only the rows where the member is the first star of a resolved pair are used; the rows of the key `rp_as_secondary` are stored in `t4_info.json` but not read here.
2. `count(variant, mode)` builds the groups. Mode `old`: one group per central star. The other modes: all accepted pairs are joined into connected groups (stars linked through shared members end up in one group).
3. The total of a group is the sum over its members, plus 1 for every resolved-pair partner that is not itself a member.
4. The groups are sorted by the number of stars, largest first.
5. The main block runs both variants in all four modes and records, for each, the distribution of group sizes and the place of TYC 7188-1606-1 (Gaia DR4 5448465052078103040).

**Outputs.** Eight tables `out/t4_systems_<variant>_<mode>.csv` (columns `a_id`, `n_bodies`, `n_stars_listed`, `member_ids`, `n_primaries`, `acc_only_members`, `members`, `rp_extra`) and `out/s4_summary.json` (one block per variant and mode).

**In the paper.** Section 2.4: 209 / 33 / 1 / 1 candidate systems of 4 / 5 / 6 / 7 stars: `out/s4_summary.json`, lines 121 to 124 (block `elbadry/dedup`, key `by_bodies`). 214 / 28 / 1 / 1 if an acceleration alone is not counted: lines 145 to 148 (block `elbadry/noacc`). Five groups have a member counted as two for an acceleration alone: line 130 (`groups_with_acc_only`). Not in the paper: TYC 7188-1606-1 is counted as 7 stars and is first in every block (lines 127 and 128 for `elbadry/dedup`); in mode `strict` the distribution is 50 groups of 3, 169 of 4, 24 of 5 and 1 of 7 (lines 169 to 172).

**Run.** `python s4_count.py` from `selection/`. No network needed.

**Time.** under 1 second

### `s5_fields.py`

**Question.** Which stars that look like each central star (similar parallax and proper motion) lie at its real place and at 16 shifted places on the sky?

**Inputs.** `out/t1_primaries.csv`; archive table `gaiadr4.gaia_source` (tag `s5_cones`).

**Steps.**
1. For each central star takes 17 places: the real one and 16 shifted ones, 0.5 and 1.0 degrees away in 8 directions (every 45 degrees).
2. At each place asks for a cone of radius 12 500 au (`12.5 * parallax` arcsec).
3. The filter runs on the archive side (`cond`): only stars that resemble the central star in parallax and proper motion come back. The filter is wider than the pair rule for neighbours more than 0.5 arcsec from the centre.
4. Four central stars go into one query. A query that fails is split in two and asked again.
5. Each returned star is given the number of the cone in which it lies: 0 is the real place, 1 to 16 are the shifts.

The docstring records one difference from `PREREG.md`: the plan was to download each 1-degree field whole, but such queries do not fit into the 60 s of anonymous access, so only the cones are fetched. The shifts, the rule and the counting are unchanged.

**Outputs.** `out/t5_cones.csv` (`a_id`, `cone`, the `gaia_source` columns with the prefix `b_`), `out/s5_fields_summary.json`.

**In the paper.** Not used in the paper directly; it gives the data for the 16 repeats of Section 2.5. `out/s5_fields_summary.json`, lines 3, 4 and 6: all 2077 central stars answered, none failed, 2683 rows.

**Run.** `python s5_fields.py` from `selection/`.

**Time.** about 2 minutes (139 s)

### `s5_shift.py`

**Question.** If every central star is moved to 16 other places on the sky, how many companions does the same pair rule find there, where no real companion can be?

**Inputs.** `out/t1_primaries.csv`, `out/t5_cones.csv`, `out/s5_fields_summary.json`, `out/t3_bound_elbadry.csv`, `out/t3_bound_plan.csv`, `out/t4_systems_elbadry_dedup.csv`; the rule in `crit.py` and the counting rule of `s4_count.py`; archive tables of step 4a for the chance companions (tags `s5_nss_two`, `s5_nss_multi`, `s5_nss_acc`, `s5_nss_ecl`, `s5_nss_rp`).

**Steps.**
1. Block 1, check on known pairs. With no shift, the fields of step 5a must give back the accepted pairs of step 3. They give 251 of 252 and no extra pair. The missing pair is 0.2357 arcsec apart, and the fields are complete only beyond 0.5 arcsec.
2. Block 2, the shifts. For each of the 16 shifts and each central star, the script searches within 10 000 au of the shifted place with the main pair rule. The real members of the group are left out, and the script stops if one of them turns up at a shifted place. Every star found is a chance companion.
3. Density of look-alike stars. Counts the stars of the fields at the real places (without the central stars and their group members) and the mean number per shift. The code sets no threshold for the ratio, so it does not say what value would count as a failed check.
4. Block 3, stars counted for the chance companions. Asks the same Gaia tables as step 4a and applies `bodies` of `s4_count.py` in mode `dedup`, plus 1 for each resolved-pair partner.
5. Per shift, counts the chance companions within 10 000 au and within 6500 au (`AU_TIGHT`, chosen to cover C at 6453 au and D at 6466 au from A; `PREREG_EN_SUMMARY.md` names 6450 au), and the central stars that gain at least 1 or at least 3 chance stars. The means over the 16 shifts give the keys `R1_...`, `R2_...`, `R2b_...` and `expected_...`. `upper95_if_zero_independent` is 3 divided by the number of shifts. The block `model` multiplies the rate of chance companions by the share of them that count two or three stars.
6. Block 4, other settings. Repeats the search at the real places and at the shifted places with a radius of 7500 and 12 500 au, with the motion term times 0.8 and 1.2, and with variant `plan`.

**Outputs.** `out/t5_chance.csv` (columns `shift`, `rho`, `pa`, `a_id`, `b_id`, `sep`, `sep_au`, `b_G`, `b_bodies`, `b_why`) and `out/s5_summary.json`. The script prints the summary and then one line per shift.

**In the paper.** Section 2.5: 16 repeats give 5 chance companions, about 0.3 per search, all single sources. `out/s5_summary.json`, line 248 (`expected_false_companions_10000au_per_search` 0.3125, which is 5/16); `out/t5_chance.csv` (5 rows, `b_bodies` 1 in each). The 95 % upper limit of 0.19 per search: line 250 (0.1875, which is 3/16). No repeat has a central star that gains 3 chance stars: lines 241, 243 and 245 (0.0). Not in the paper: the check on known pairs (lines 9, 10 and 17); the density numbers, 73 look-alike stars at the real places against 17.69 per shift, ratio 4.127 (lines 24 to 26); one of the five chance companions lies within 6500 au (line 242, 0.0625); block 4 in lines 259 to 296, where TYC 7188-1606-1 keeps 2 companions under every setting (lines 263, 269, 275, 281, 287, 293).

**Run.** `python s5_shift.py` from `selection/`.

**Time.** 3 seconds

### `s6_inject.py`

**Question.** If a bound companion on a random orbit is placed next to every central star, how often does the pair rule accept it?

**Inputs.** `out/t1_primaries.csv`; `out/t2_cone_sources.csv` (only to learn the typical errors of Gaia sources of each brightness).

**Steps.**
1. Typical errors. From the neighbours of step 2 takes the median error of parallax and of proper motion in brightness steps of 0.5 magnitude.
2. For each of the 2077 central stars draws 20 artificial companions (`NPER = 20`): semi-major axis (half the long axis of the orbit) from 50 to 15 000 au, uniform in the logarithm; eccentricity (how stretched the orbit is) from 0 to 0.9; total mass from 1 to 3.5 solar masses; random position on the orbit and random orientation.
3. Projects the position and the velocity of the companion onto the sky and drops companions that fall beyond 10 000 au.
4. Gives the companion a brightness 0 to 6 magnitudes fainter than the central star (not fainter than G = 20.5), the parallax of the central star, and its proper motion plus the orbital motion. Adds random errors: one draw with the typical error of that brightness, minus one draw with the error of the central star.
5. Applies both variants of the pair rule and writes one row per companion.
6. Computes the share accepted: for all companions in both variants, and for groups by separation, by brightness difference, by parallax, for companions like C of TYC 7188-1606-1 and for separations of 1 arcsec or more. These group shares use variant `plan` (the helper `frac`, line 90, reads `plan_ok` unless told otherwise).

The random seed is fixed in the script (line 21), so a re-run gives the same table.

**Outputs.** `out/t6_inject.csv` (columns `a_id`, `plx`, `a_au`, `e`, `M`, `sep_au`, `sep_arcsec`, `dG`, `G_b`, `v_tan_kms`, `plan_ok`, `plan_why`, `elbadry_ok`, `elbadry_why`), `out/s6_summary.json`.

**In the paper.** Section 2.5: of 41 540 artificial companions, 39 294 fall within 10 000 au, and the rule keeps 99.6 % of these. `out/s6_summary.json`: line 2 (`injected` 39294), lines 10 and 11 (`elbadry`: `found` 39136, `frac` 0.996). The number 41 540 is 2077 times 20 and is not printed in any output. Not in the paper: variant `plan` keeps 39 234 (lines 5 and 6); companions like C, 515 of 517 with variant `plan` (lines 80 to 82).

**Run.** `python s6_inject.py` from `selection/`. No network needed.

**Time.** 11 seconds

### `s7_tyc_field.py`

**Question.** Given the real density of stars in the 5-degree field around star A of TYC 7188-1606-1, how often does a star pass the pair rule by chance, and can stars that share the space motion of A explain the companions?

**Inputs.** Archive table `gaiadr4.gaia_source`: the row of A (tag `s7_A`) and the field of radius 5 degrees around A with a parallax of 10 to 30 mas, more than 5 times its error (tag `s7_field`).

**Steps.**
1. Fetches A, then the field in 10 strips of declination (the sky coordinate that runs north to south), so that each query fits into 60 s.
2. Removes the five sources of the system itself (A, B, C, D and the faint source next to B) and sources without proper motion. 949 field stars remain.
3. Block 1. Moves A to 2000 random places in the ring from 0.5 to 4.5 degrees (seed 7188) and applies the main pair rule to the field stars within 10 000 au of each place. Counts the places with at least one hit within 10 000 au, and with at least one and at least two hits within 6500 au.
4. Block 2. Counts the field stars that would pass the rule if they stood 114 arcsec (6450 au) from A, and scales this number by the area of a 114-arcsec circle over the area of the field.
5. Block 3. Computes the space velocity of A from its radial velocity and its proper motion. For each field star with a parallax within 5 mas of that of A, computes the proper motion that the star would have with the velocity of A, and turns the difference from its real proper motion into km/s (`dv_tan`). Keeps the stars below 3 km/s and scales their number to a 114-arcsec circle in the same way. This is the test for the Carina-Near moving group (stars that drift through space together), of which A is a candidate member. The script uses no membership list of the group, and it does not use the radial velocities of the field stars.

**Outputs.** `out/t7_carina_near_comoving.csv` (columns `source_id`, `d_deg`, `plx`, `dv_tan`, `G`, `rv`), `out/s7_summary.json` (blocks `shifts`, `analytic`, `carina_near`).

**In the paper.** Section 2.5: A moved to 2000 places, no chance companion within 10 000 au. `out/s7_summary.json`, lines 18 and 21 (`n` 2000, `ge1_within_10000au` 0). Section 3.2, paragraph "Chance": two stars within 5 degrees move like A to within 3 km/s, the nearest is 2.5 degrees away, and 8e-5 such stars are expected within 114 arcsec: line 32 (`comoving_dv_lt3` 2), line 39 (`d_deg` 2.463), line 34 (`expected_within_114arcsec` 8.02e-05). Not in the paper: 949 field stars (line 2); no field star would pass the rule at 114 arcsec (line 25).

**Run.** `python s7_tyc_field.py` from `selection/`. This step needs numpy below 2. Lines 36 to 39 write the edges of the declination strips into the query text with `!r`. numpy 1.x prints such a number as plain digits. numpy 2 prints it as `np.float64(...)`, so the query text changes, the cache key changes with it, and the saved answers in `raw/` are not found.

**Time.** 2 seconds

### `s8_hip66514.py`

**Question.** What does the counting rule give for HIP 66514, which the Multiple Star Catalog of Tokovinin lists as a system of five stars?

**Inputs.** The eight tables `out/t4_systems_<variant>_<mode>.csv`; archive tables `gaiadr4.nss_multiple_orbits` (tag `s8_multi`) and `gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0` (tag `s8_k2a0`) for the source Gaia DR4 1475763102349388032.

**Steps.**
1. Fetches the two-orbit record of the star.
2. Fetches its row in the validation table and keeps `strict_sample` and the columns whose names start with `dbic`. The script does not say what the `dbic` columns measure.
3. Reads the number of stars of its group in each of the eight combinations of variant and mode.

**Outputs.** `out/s8_summary.json`.

**In the paper.** Section 2.4: two orbits (371 d and 11.6 d), significance 1.3, and the second orbit fails the strict-sample criteria. `out/s8_summary.json`: lines 7 to 9 (`period` 371.145, `period2` 11.576, `significance` 1.306), line 15 (`strict_sample` false). The group counts 6 stars in the modes `old`, `dedup` and `noacc` (lines 22, 27, 32, 42, 47, 52) and 5 in mode `strict` (lines 37 and 57).

**Run.** `python s8_hip66514.py` from `selection/`.

**Time.** under 1 second

### `s9_candidates.py`

**Question.** Which stars make up each of the 244 candidate systems, how many stars does each member count for, and which members carry a quality warning?

**Inputs.** `out/t4_systems_elbadry_dedup.csv`, `out/t4_info.json` (through `s4_count.py`); archive table `gaiadr4.gaia_source` (tag `s9_src`).

**Steps.**
1. Reads the 244 groups of the main variant in mode `dedup`: their members and their extra resolved-pair partners.
2. Fetches position, parallax, brightness and three quality columns of all these sources: `ruwe` (a number that says how badly the single-star model fits the measured positions; values above 1.4 are commonly read as a warning), `unreliable_astrometry` and `astrometry_origin`.
3. Writes one row per member with its role: `primary` (the central star), `neighbour` (a companion that passed the pair rule) or `resolved pair partner`.
4. Writes how many stars the member counts for and why (`count_basis`: "two orbits", "one orbit", "eclipsing binary", "acceleration only", "single source" or "listed in nss_resolved_pair"), its orbit solutions with periods in days (`nss`) and its distance from the central star on the sky (`sep_au`).
5. Marks a member as kept (`kept_after_cleaning`) if it has a row in `gaia_source` and `unreliable_astrometry` is not true. The flags only mark members; no member is removed from the list.
6. Counts each system twice more: without the members that are not kept (`n_bodies_after_cleaning`) and with an acceleration alone adding no star (`n_bodies_without_acceleration`).

The systems are numbered in the order of the input table, so system 1 is TYC 7188-1606-1 and system 2 is HIP 66514.

**Outputs.** `out/candidates_final.csv` (501 rows; columns `system`, `n_bodies`, `primary`, `member`, `role`, `bodies_from_member`, `count_basis`, `nss`, `sep_au`, `parallax`, `parallax_error`, `G`, `in_gaia_source`, `unreliable_astrometry`, `ruwe`, `astrometry_origin`, `kept_after_cleaning`, `n_bodies_after_cleaning`, `n_bodies_without_acceleration`) and `out/s9_summary.json`. [`candidates_final.csv`](../candidates_final.csv) in the package root is a copy of the first file.

**In the paper.** Sections 2.3 and 2.4: 244 candidate systems with 501 members: `out/s9_summary.json`, lines 2 and 3. 194 / 32 / 1 / 1 systems of 4 / 5 / 6 / 7 stars without the 18 members flagged `unreliable_astrometry`: lines 13 to 16, with the 18 members listed in lines 34 to 51. 16 systems fall below four stars: lines 11 and 12 (1 + 15). 214 / 28 / 1 / 1 if an acceleration alone is not counted: lines 19 to 22, with the five members concerned in lines 26 to 30. The table of 35 systems in the paper is printed from this list by `preprint/table2.py`. Not in the paper: 104 members have a RUWE above 1.4 (line 58) and 220 members have no RUWE in `gaia_source` (lines 54 to 56).

**Run.** `python s9_candidates.py` from `selection/`.

**Time.** under 1 second
