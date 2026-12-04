"""Parallax of C with and without scan-angle terms (Section 4, item 1 of the paper).

Run from the package root:  python3 recheck/parallax_scan_terms.py
Uses the reader and the model of astrometry.py. The orbit shapes are the best
values printed in astrometry_out.txt (free fit, and fit with scan-angle terms).
The errors are for these shapes held fixed.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import astrometry as a  # noqa: E402

C = a.read("C")
sig = np.hypot(C["err"], 0.314)
CASES = [
    ("no scan-angle terms, free-fit orbit", a.base(C), (477.299943, 0.200254262, 204.454578)),
    ("no scan-angle terms, catalogue orbit", a.base(C), a.C_ORB),
    ("scan-angle harmonics 2 and 3", a.base(C, harmonics=(2, 3)), (475.984724, 0.226637101, 228.060014)),
]
for label, M, orb in CASES:
    b, cov, chi = a.ls(np.column_stack((M, a.orbit(C, orb))), C["y"], sig)
    a0 = np.linalg.svd(b[-4:].reshape(2, 2), compute_uv=False)[0]
    print("%-38s parallax %.3f +- %.3f mas, a0 %.3f mas, chi2 %.2f" % (label, b[4], np.sqrt(cov[4, 4]), a0, chi))
