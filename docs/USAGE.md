# How to use the `dr4-multiples` command

## What it is

One command with three actions:

1. `check`: compare the numbers of the paper with the output files.
2. `system`: show the candidate system that has a given star as a member.
3. `reproduce`: run the scripts again and compare what they write with the files of the repository.

The command does not change the scripts, tables or outputs of the repository. It reads them, runs the scripts in a temporary copy, and takes its rules from them.

Words used on this page:

- Gaia DR4 source id: the long number by which the Gaia DR4 catalogue names a star (column `source_id` in the tables).
- Central star: a star of the searched sample, one of the 2077 stars with two orbits around which the search was run.
- Neighbour: any other source within 10 000 au of a central star on the sky (au is the astronomical unit, the Earth-Sun distance).
- Pair rule: the test that two stars have the same distance and the same motion on the sky, within their errors (El-Badry, Rix and Heintz 2021). It is in [`selection/crit.py`](../selection/crit.py).
- Companion: a neighbour that passes the pair rule. In the output of the command such a star has the role `neighbour`.
- Candidate system: a central star with its companions. The list holds 244 of them, with 501 members.
- Gaia archive: the ESA site with the public data of the Gaia telescope. The command only reads it.
- Exit code: the number a command hands back when it ends. 0 means all went well.

## Installation, once

Python 3.12 is needed: the package was installed and tested with this version only. From the repository folder:

```bash
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/pip install --no-deps -e .
```

The first line makes the folder `.venv`, a separate place for libraries that git ignores. The second line downloads numpy, scipy, matplotlib and pytest into it, in the exact versions of [`requirements.txt`](../requirements.txt) (numpy 1.26.4, scipy 1.13.0, matplotlib 3.9.4). The third line installs the command itself.

After that the command is run as `.venv/bin/dr4-multiples`.

numpy must stay below version 2. The step [`selection/s7_tyc_field.py`](../selection/s7_tyc_field.py) puts numpy numbers into the text of its archive queries (line 39). With numpy 2 these numbers are written differently, the text of the query changes, and the saved answer of the archive is no longer found. [`pyproject.toml`](../pyproject.toml) therefore asks for numpy below 2, and `reproduce` refuses to start the part `search` if numpy 2 is installed.

[`uv.lock`](../uv.lock) is for those who install libraries with the program `uv`. It holds the same versions of numpy, scipy and matplotlib. Installation with `uv` was not tested.

The command finds the repository when it is run inside the repository folder. From another folder, name the repository with `--root <folder>` before the action, or set the environment variable `DR4_MULTIPLES_ROOT`. If the repository is not found, the command says so and ends with exit code 2.

## `dr4-multiples check`

**Question.** Do the numbers of the paper agree with the output files?

**What it does.** It runs [`check_paper_numbers.py`](../check_paper_numbers.py) from the repository root and hands back its exit code. The script is described in [paper_numbers.md](paper_numbers.md).

**What it prints.** One line per number, starting with `ok` or `FAIL`. The last line is `All numbers agree.` when every line is `ok`.

**Exit code.** 0 if all numbers agree, 1 if any line fails.

**Run.**

```bash
.venv/bin/dr4-multiples check
```

## `dr4-multiples system <id>`

**Question.** Which candidate system has this star as a member, and how were its stars counted?

**Reads.** Only [`candidates_final.csv`](../candidates_final.csv). No network is needed.

**What it does.** It looks for the Gaia DR4 source id among the 501 members of the list. The id of any member works, not only that of the central star.

**Run.**

```bash
.venv/bin/dr4-multiples system 5448465052078103040
```

**What it prints.** The output of this command:

```text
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

How to read it:

1. `Candidate system 1 of 244`: the number of the system in the list of 244.
2. `Stars counted: 7`: how many stars the candidate system counts.
3. `Central star`: the star around which the search was run. If you asked for another member, a line `Asked for:` follows with its id and role.
4. The table has one row per Gaia source. `stars` is the number of stars this source counts for, `why` gives the reason, `sep, au` is the distance on the sky from the central star in au.
5. `Orbit solutions`: the orbits in the Gaia catalogue, with the period P in days.
6. Two lines with another count: without the members whose astrometry (position measurements) Gaia flags as unreliable, and without the stars added for an acceleration alone.
7. `Data`: where the answer comes from.
8. The last `Note`: whether the system was checked one by one.

Values in the column `why`:

| Value | Meaning | Stars |
|---|---|---|
| `two orbits` | the source has two orbits in the catalogue | 3 |
| `one orbit` | one orbit | 2 |
| `eclipsing binary` | an eclipsing binary (one star passes in front of the other) | 2 |
| `acceleration only` | no orbit, only an acceleration is seen | 2 |
| `single source` | a single source | 1 |
| `listed in nss_resolved_pair` | the second star of a close pair that Gaia sees as two sources | 1 |

No member of the list has the value `eclipsing binary`.

The column `flags` can hold `unreliable astrometry` (18 members of the list), `acceleration only` (5 members) and `not in gaia_source` (the source has no row in the main Gaia table; no member of the list). A `-` means no flag.

The list is an automatic selection. For every system except the two at the top, the last line is `Note: automatic selection, not checked one by one`. Only systems 1 and 2 were checked one by one.

**Option `--json`.** The same answer as JSON (a text format for programs). The main keys are `stars_counted`, `central_star`, `vetting`, `notes` and `members`; each member has `gaia_dr4_source_id`, `role`, `stars_counted`, `count_basis` (the column `why`), `gaia_orbits`, `separation_au` and `flags`.

**Exit code.** 0 if the star is in the list. 1 if it is not: the command says so and suggests `--live`. 2 if the id is not a number.

### `dr4-multiples system <id> --live`

**Question.** What do the same rules give for any Gaia DR4 source, if the Gaia archive is asked now?

**What it queries.** The public Gaia archive at `gea.esac.esa.int`, in this order:

1. The row of the star in the main table `gaia_source` (one query).
2. Every source in a circle of 10 000 au around it, from `gaia_source` (two queries: the rows, and a count that checks the answer is complete). The radius in arcsec is 10 times the parallax in mas (the parallax is the yearly apparent shift of a star, which gives its distance).
3. The pair rule is applied to every source in the circle. No query is needed.
4. For the star and its companions, the Gaia tables of binary stars (seven queries): `nss_two_body_orbit`, `nss_multiple_orbits`, `nss_acceleration_astro`, `vari_eclipsing_binary`, `nss_resolved_pair` (asked twice, for the first and for the second star of a pair) and `nss_orbital_alternative_validation_criteria_k2_a0`.
5. The stars are counted with the counting code of the search.
6. The quality columns of all members, from `gaia_source` (one query).

That is 11 queries when the star and its companions fit into one batch of 100 sources, which is the usual case. A first request took about ten seconds in test runs for TYC 7188-1606-1.

**Read only.** The queries only ask for rows. They are sent without a login, at most four at a time, and nothing is uploaded to the archive.

**Cache folder.** Every answer of the archive is saved as a file, with a log `queries.jsonl` of the queries sent. A second request for the same star reads the saved answers and sends nothing. The folder is `.cache/dr4-multiples` in your home folder. If the environment variable `XDG_CACHE_HOME` is set, it is `dr4-multiples` inside that folder. Another place can be given with `--cache-dir <folder>` or with the environment variable `DR4_MULTIPLES_CACHE`. The cache folder has to be outside the repository; otherwise the command refuses to start. `--refresh` asks the archive again and ignores the saved answers.

**Run.**

```bash
.venv/bin/dr4-multiples system 5448465052078103040 --live
```

**What it prints.** The same layout as without `--live`, with these differences:

- The first line is `Candidate system from a live query of the Gaia DR4 archive`, with no system number. If no neighbour passes the pair rule, it is `No candidate system: no star within 10 000 au passes the pair rule`.
- The line `Data:` says where the answer comes from: `N queries sent now` (N queries went to the archive during this run) or `answers saved earlier in the cache folder, no query sent now`.
- Lines `Note:` say how the star stands to the paper:

| Note | Meaning |
|---|---|
| `one of the 2077 central stars of the paper` | The star is in the searched sample. A second note follows: `it is the central star of system N of the published list`, or `the published list has no system for it`. |
| `not a central star of the paper; it is a member of system N of the published list ...` | The star is a member of the list but not a central star. Here the search was run around this star, not around the central star of its system, and the result is not part of the list. |
| `outside the sample of the paper, same rules applied, not part of the published list` | The star is neither a central star nor a member of the list. |
| `the paper lists only stars with at least one neighbour that passes the pair rule` | Added when the star has no companion. |

- The last `Note` is `automatic selection, not checked one by one`, except for the central stars of systems 1 and 2.

With `--json` the answer has six more keys: `archive_queries_sent`, `sources_within_10000_au`, `no_wide_companion`, `in_paper_sample`, `published_system_number` and `cache_folder`.

**Exit code.** 0 if an answer was printed. 1 if the id is not in `gaia_source`, if the star has no parallax or a parallax of 1 mas or less (the search radius is set from the parallax, and the pair rule rejects such stars), if a query of the archive failed, or if the cache folder is inside the repository.

**What this mode does not show.**

1. It does not show that the stars are held together by gravity. It is the same automatic selection as in the paper.
2. For a star outside the 2077 central stars, the result is not described in the paper and nobody checked it.
3. The search is run around one star. Asked for a companion, it can give another set of members. Example: for star B (source 5448465052078627584) the live search gives 4 stars, while in the list B is a member of the candidate system of 7.
4. The answer depends on what the archive holds on the day of the query.

What is tested: for four central stars (systems 1, 2, 3 and 4) the live answer is equal to the answer from the list, member by member. This is [`tests/test_live.py`](../tests/test_live.py).

## `dr4-multiples reproduce`

**Question.** Do the scripts of the repository write the same files as the ones stored in it?

**What it does.**

1. It copies the files listed in the root `SHA256SUMS`, and that file, into a new temporary folder.
2. It runs there the commands of the section "Reproduce the paper step by step" of [`README.md`](../README.md), part by part, with the same Python that runs the command. Where the README sends the printed output of a script into a file, the same file is written in the copy.
3. After each part it finds the files that were written and compares each with the file of the same name in the repository.
4. It runs `check_paper_numbers.py` in the copy.
5. It deletes the temporary folder.

Nothing is written into the repository folder.

The parts are `search`, `check2`, `orbits_extra`, `recheck`, `novelty` and `figures`. The part `search` runs the shell script `selection/run_all.sh` on the saved answers of the archive, so it needs `bash` and no network.

**Parts and time.** Times are from one full run on a laptop at lowered priority (`taskpolicy -b` on macOS). The whole run took about 59 minutes. Yours will differ.

| Part | What it runs | Time |
|---|---|---|
| `search` | `bash run_all.sh` in `selection/` | 195 s |
| `check2` | `check2_epoch_fit.py` (912 s), `check2_rv85.py` (250 s) | 1162 s |
| `orbits_extra` | `e1_astrometry.py` (1743 s), `e2_rv.py` (170 s) | 1913 s |
| `recheck` | `astrometry.py` (170 s), `velocity_a.py` (50 s), `velocity_c.py` (13 s), `period_controls.py` (1.9 s), `parallax_scan_terms.py` (2.0 s) | 237 s |
| `novelty` | `scripts/compare_dr.py` | 0.1 s |
| `figures` | `fig1.py` (1.9 s), `fig2.py` (1.3 s), `fig3.py` (2.1 s), `stability.py` (0.0 s) | 5.3 s |
| number check | `check_paper_numbers.py` | 0.1 s |

**What it prints.** First the temporary folder and the number of files copied. Then one line per command, with `ok` or `FAILED` and the time; for a failed command the last lines of its error text follow. After each part comes a line of counts, and the names of the files that are not identical:

- `identical`: the file written in the copy has the same SHA-256 checksum (a fingerprint of the content) as the file in the repository. The two files are the same, byte for byte.
- `differ`: a result file is not the same. Its name is printed. For `preprint/stability.py`, whose output the README does not send into a file, the printed text is compared with `preprint/stability_out.txt`.
- `new`: a file appeared that the list of `SHA256SUMS` does not hold. In the part `search`, a new file in `selection/raw/` means that a script asked the Gaia archive instead of reading a saved answer.
- `figure files that differ`: a `.png` or `.pdf` file is not the same in bytes. Figure files are reported apart because they carry a creation date and a library version inside: a re-run gives the same picture but not always the same bytes. They do not count as a difference of results.

After the last part come the line of the number check and a `Summary` line with the totals, the number of failed commands and the total time.

**Result of the measured run.** 55 files identical, 0 differ, 0 new, 6 figure files differ in bytes, 0 commands failed. The number check ended with `All numbers agree.`

**Options.**

- `--list`: print the parts and their commands and run nothing.
- `--part NAME`: run one part only, for example `--part search`. The option can be given more than once. The number check runs in every case.
- `--keep`: do not delete the temporary folder. Its path is printed at the end.
- `--strict`: exit code 1 if any written file is not identical, new files and figure files included.

**Exit code.** 0 if every command ran and the number check passed. 1 if a command or the number check failed, or with `--strict` as described above. 2 if numpy 2 is installed and the part `search` is among the parts to run (it is when no `--part` is given): the command then starts nothing, so that no script goes to the archive.

**Run.**

```bash
.venv/bin/dr4-multiples reproduce
```

## Tests

All tests:

```bash
.venv/bin/python -m pytest
```

Without the tests that query the Gaia archive:

```bash
.venv/bin/python -m pytest -m "not live"
```

Only the tests that query the archive: `.venv/bin/python -m pytest -m live`.

What each file checks:

| File | What it checks |
|---|---|
| [`tests/test_rules.py`](../tests/test_rules.py) | The rules of the package give the stored outputs, from the saved data. The pair rule, applied to all 111 626 neighbours of the 2077 central stars, gives the same 252 pairs around 244 central stars. The counting code gives the four stored tables of systems. The candidate list is built again and is equal to `candidates_final.csv` byte for byte: 244 systems, 501 rows. The query texts are those of the search scripts and lead to the saved answers in `selection/raw/`. The four imported scripts have the checksums listed in `SHA256SUMS`. |
| [`tests/test_cli.py`](../tests/test_cli.py) | The command itself. `system 5448465052078103040` gives 7 stars and exit code 0, as text and as JSON. An id that is not in the list gives exit code 1, an id that is not a number gives 2. Every one of the 501 members finds its own system, with the right count. The flags add up to 18 and 5. `check` gives exit code 0. `reproduce --list` prints the commands. `reproduce --part novelty --strict` gives identical outputs and leaves every file of the repository untouched. A cache folder inside the repository is refused before any query is sent. The command works from another folder when `DR4_MULTIPLES_ROOT` is set. The version number of the command is that of `pyproject.toml`. |
| [`tests/test_live.py`](../tests/test_live.py) | Marked `live`: these tests query the Gaia archive. For the central stars of systems 1, 2, 3 and 4 the live answer equals the answer from the list. For star B, a companion in system 1, the live answer carries the note that it is not a central star of the paper. |
| [`tests/conftest.py`](../tests/conftest.py) | Shared setup, no tests of its own. It also checks that the Gaia archive can be reached; if not, the `live` tests are skipped. |

Measured: without the network `23 passed, 5 deselected in 2.21s`; the network tests `5 passed, 23 deselected in 49.82s`.

## Rules re-implemented in the package

The code of the command is in `src/dr4_multiples/`. It does not copy the pair rule or the counting rule. It imports them as they are from four scripts of the search:

- [`selection/crit.py`](../selection/crit.py): the pair rule.
- [`selection/s4_count.py`](../selection/s4_count.py): the count of stars and the joining of pairs into systems.
- [`selection/s2_neighbours.py`](../selection/s2_neighbours.py): the query of the circle around a star and the distance on the sky.
- [`selection/gtap.py`](../selection/gtap.py): access to the archive and the saving of its answers.

`tests/test_rules.py` checks that these four files have the checksums listed in the root `SHA256SUMS`, that they are loaded from `selection/`, and that the counting code, run through the package, gives the stored tables `selection/out/t4_systems_elbadry_*.csv`.

Three things are written again in the package, because their scripts cannot be imported: those scripts start their work and write files as soon as they are loaded.

| What | Repeated from | How the tests tie it to the script |
|---|---|---|
| The selection loop (`select_companions` in [`rules.py`](../src/dr4_multiples/rules.py)) | [`selection/s3_select.py`](../selection/s3_select.py) | The same 252 pairs as `selection/out/t3_bound_elbadry.csv`, with the same separations. |
| The assembly of the rows of the list (`orbit_text`, `count_basis` and `candidate_rows` in `rules.py`) | [`selection/s9_candidates.py`](../selection/s9_candidates.py) | The list built by the package is equal to `candidates_final.csv` byte for byte. |
| The texts of the archive queries (`NSS_QUERIES` and `SOURCE_QUERY` in `rules.py`) | [`selection/s4_nss.py`](../selection/s4_nss.py), `selection/s9_candidates.py` | Each text is found in the script, and the queries built from the texts have the file names of the saved answers in `selection/raw/`. |

[`live.py`](../src/dr4_multiples/live.py) strings these pieces together for `--live`, in the order of the search. It differs from the search in one point: it runs around one star, while the search joins the groups of central stars that share a member. In the list no system has two central stars, so for the 244 systems the two ways give the same members. The tests in `tests/test_live.py` compare the two for four central stars.
