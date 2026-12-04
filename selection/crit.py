"""Pair rule: does a neighbour move through space together with the central star?

Question: do two Gaia sources have the same distance and the same motion on the sky,
within their errors, so that they can be one wide pair?

One function, check(), holds the rule in two variants.

Variant "elbadry" (the main one) is the rule of El-Badry, Rix & Heintz 2021
(arXiv:2101.05282, section 2):
  both stars: parallax > 1 mas, parallax_over_error > 5, parallax_error < 2 mas, G magnitude present;
  parallaxes agree: |plx_A - plx_B| <= b*sqrt(e_A^2 + e_B^2), b = 6 closer than 4 arcsec, else 3;
  proper motions agree: dmu <= 0.44*plx_A^1.5*sep^-0.5 + 2*sigma, with sigma from their
  equation 5 (the error along the direction of the proper-motion difference).
Variant "plan" is the rule of the first run of this search (it gave 245 systems and 253 pairs):
  neighbour only: parallax/parallax_error >= 5 and parallax_error <= 2;
  the same parallax test and the same term 0.44*plx^1.5*sep^-0.5;
  sigma = square root of the sum of squares of ALL four proper-motion errors.
The search radius is 10 000 au in both variants (El-Badry et al. use 1 pc).
pmcoef multiplies the 0.44 term (stability check in s5_shift.py).

Inputs: two rows of gaia_source (dicts) and their separation in arcsec.
Returns: (passed?, reason of the rejection or '', dmu, limit); dmu and limit in mas/yr.
Writes no files. The other scripts import this module; it is not run on its own.
"""
import math

# Main variant of the rule: the exact rule of El-Badry et al. The first run of the search used "plan".
MAIN = "elbadry"


def f(x):
    return float(x) if x not in ("", None) else None


def check(a, b, sep, variant="plan", pmcoef=1.0):
    ap, ape, bp, bpe = f(a["parallax"]), f(a["parallax_error"]), f(b["parallax"]), f(b["parallax_error"])
    if bp is None or bpe is None or f(b["pmra"]) is None:
        return False, "neighbour has no parallax or proper motion", None, None
    if ap is None or f(a["pmra"]) is None:
        return False, "central star has no proper motion", None, None
    if ap <= 1:  # as in step 1; matters for the reverse check, where the neighbour takes the place of the central star
        return False, "central star parallax <= 1", None, None
    if variant == "elbadry":
        for x, xe, g in ((ap, ape, a.get("phot_g_mean_mag")), (bp, bpe, b.get("phot_g_mean_mag"))):
            if not (x > 1 and x / xe > 5 and xe < 2 and g not in ("", None)):
                return False, "parallax quality (both stars)", None, None
    else:
        if bp / bpe < 5 or bpe > 2:
            return False, "parallax quality of the neighbour", None, None
    bb = 6 if sep < 4 else 3
    if abs(ap - bp) > bb * math.hypot(ape, bpe):
        return False, "parallaxes do not match", None, None
    dra = f(a["pmra"]) - f(b["pmra"]); dde = f(a["pmdec"]) - f(b["pmdec"])
    dmu = math.hypot(dra, dde)
    era2 = f(a["pmra_error"]) ** 2 + f(b["pmra_error"]) ** 2
    ede2 = f(a["pmdec_error"]) ** 2 + f(b["pmdec_error"]) ** 2
    if variant == "elbadry":
        sd = math.sqrt(era2 * dra ** 2 + ede2 * dde ** 2) / dmu if dmu > 0 else math.sqrt(min(era2, ede2))
    else:
        sd = math.sqrt(era2 + ede2)
    lim = pmcoef * 0.44 * ap ** 1.5 * max(sep, 1e-3) ** -0.5 + 2 * sd
    if dmu > lim:
        return False, "proper motions do not match", dmu, lim
    return True, "", dmu, lim
