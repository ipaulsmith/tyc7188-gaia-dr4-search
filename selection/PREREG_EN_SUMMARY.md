# English summary of PREREG.md

`PREREG.md` is the original Russian text and is included unedited. Its SHA-256 and the
UTC time when it was recorded are in `PREREG.sha256.txt`
(`efe32922ad489798e6a4a978cbef5c2c40467b67a2335bc9e1dcf411f2bbf278`, 2026-12-04T17:25:34Z).
This file is a summary written afterwards. If the two differ, `PREREG.md` is the record.

**When.** Written on 4 December 2026, before the first run of `s5_shift.py`,
`s6_inject.py` and `s7_tyc_field.py`. The time of the first archive query of step 5 is
in `out/queries.jsonl`.

**What is shifted.** Each of the 2077 central stars, together with its real neighbours,
is moved to another place on the sky, and companions are searched for around the new
place with the same rules (`crit.py`; variant `plan` is named as the main one and
`elbadry` as the additional one). Anything found at the new place is there by chance.
There are 16 shifts, the same for all stars: 8 position angles (0, 45, ..., 315 deg) at
0.5 deg and at 1.0 deg. One shift of all 2077 stars is one full repeat of the search.
El-Badry, Rix and Heintz (2021, Section 3) shifted by 0.5 deg. The difference from them:
the whole group is moved, not each star alone, so that close pairs inside groups stay
together. For speed each field (1 deg plus the search radius) is downloaded once with a
server-side filter that is wider than the selection rules for all neighbours farther
than 0.5 arcsec from the centre. Neighbours closer than 0.5 arcsec are not covered
(less than 1e-5 of the area).

**Numbers to be computed.**

- R1: mean number of chance companions per central star and per direction, within
  10 000 au and separately within 6450 au (the A to C distance in TYC 7188-1606-1).
- R2: fraction of the 16 full repeats in which at least one central star gets chance
  companions within 6450 au that add 3 or more bodies (as C + Cb + D do in
  TYC 7188-1606-1). Bodies are counted with the same rules as in step 4 (`dedup`).
- R2b: the same with one chance body within 6450 au.
- Expected number of false finds in the whole search: mean over the 16 repeats of the
  number of central stars that gain 3 or more chance bodies within 6450 au. If the
  repeats give zero, the 95 % upper limit is 3/16 per search. The repeats are treated
  as independent because the shifted fields do not overlap. A model estimate is added:
  rate of chance neighbours per star times the share of them that are systems of 3 or
  more bodies.

**Checks of the method.** With no shift the same fields must return the same pairs as
step 3. No real member of a group may be found at a shifted place. The density of
similar stars at the shifted places is compared with the density around the real place.

**What was chosen after the find (stated openly).** The scale of 6450 au (114 arcsec)
and the threshold of 3 or more bodies come from the find itself. The modes `noacc` and
`strict` and the variant `elbadry` were added after the find. Whether the 10 000 au
radius, the solution types and the parallax limit of 1 mas were fixed before the find
cannot be shown from the files: all the old scripts carry one modification time.

**Planted companions (`s6_inject.py`).** To each of the 2077 central stars a companion
on a random orbit is added 20 times: semi-major axis 50 to 15 000 au (uniform in log),
eccentricity uniform 0 to 0.9, pair mass 1 to 3.5 solar masses, random inclination and
phase, companion 0 to 6 mag fainter than the central star (not fainter than 20.5), with
errors equal to the median of real stars of the same brightness from step 2. The share
recovered is the sensitivity of the rules. Stars that Gaia did not resolve or measure
are not covered by this test.

**TYC 7188-1606-1 separately (`s7_tyc_field.py`).** A field of 5 deg around A: 2000
shifts of A (ring 0.5 to 4.5 deg), chance of finding at least 1 and at least 2 chance
companions within 6450 au. Separately, stars of the Carina-Near group: field stars with
the same space velocity (tangential velocity within 3 km/s of A's velocity carried to
their place on the sky, radial velocity of A 14.4 km/s) and parallax 12.7 to 22.7 mas,
and the expected number of such stars within 114 arcsec of A.

**Note added with this summary.** The preprint uses variant `elbadry` (the exact rule
of El-Badry et al. 2021, their equation 5) as the main one. That switch was made after
the first runs, and all three tests were run again with it. The outputs of both
variants are in `out/`.
