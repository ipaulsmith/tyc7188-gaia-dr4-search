"""Figure 3: Gaia DR4 epoch radial velocities of star C folded on the astrometric orbit.
Data: ../check2/data/rvs_C.csv (EPOCH_PARAMETERS_RVS_SINGLE, rv_validity_flag = true).
Orbit shape and phase (P, e, omega, T_P) are fixed to the Gaia DR4 astrometric solution, as in
../check2/check2_rv85.py; only the amplitude K (with its sign) and the mean velocity are fitted.
Run: python fig3.py  ->  fig3.png, fig3.pdf
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ORANGE, INK, SURF = "#eb6834", "#0b0b0b", "#ffffff"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                     "xtick.minor.visible": True, "ytick.minor.visible": True})
HERE = os.path.dirname(os.path.abspath(__file__))
R = [x for x in csv.DictReader(open(os.path.join(HERE, "..", "check2", "data", "rvs_C.csv")))
     if x["rv_validity_flag"] == "true"]
t = np.array([float(x["obs_time_rv"]) for x in R])            # BJD(TCB) - 2455197.5
v = np.array([float(x["radial_velocity"]) for x in R])
s = np.array([float(x["radial_velocity_error"]) for x in R])
P, e, om, TP = 477.30875, 0.21220822, np.radians(57.666378), 2739.375 + 217.90197  # Gaia DR4 orbit of C


def kep(tt):
    M = 2 * np.pi * (tt - TP) / P
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return np.cos(nu + om) + e * np.cos(om)


X = np.column_stack([np.ones_like(t), kep(t)])
w = 1 / s ** 2
A = X * np.sqrt(w)[:, None]
b, *_ = np.linalg.lstsq(A, v * np.sqrt(w), rcond=None)
cov = np.linalg.inv(A.T @ A)
res = v - X @ b
print("N = %d, gamma = %.2f, K = %.2f +- %.2f km/s, chi2 = %.1f" % (len(t), b[0], b[1], np.sqrt(cov[1, 1]), np.sum(w * res ** 2)))

ph = ((t - TP) / P) % 1
fig = plt.figure(figsize=(7.2, 4.2), facecolor=SURF)
a1 = fig.add_axes([0.10, 0.36, 0.87, 0.60])
a2 = fig.add_axes([0.10, 0.12, 0.87, 0.24], sharex=a1)
pp = np.linspace(0, 1, 500)
a1.plot(pp, b[0] + b[1] * kep(TP + pp * P), color=INK, lw=1.5, zorder=2)
for a, y in ((a1, v), (a2, res)):
    a.errorbar(ph, y, yerr=s, fmt="o", ms=4.5, color=ORANGE, mec=SURF, mew=0.6,
               ecolor=ORANGE, elinewidth=1, capsize=0, zorder=3)
a2.axhline(0, color=INK, lw=1)
a1.set_ylabel("Radial velocity (km s$^{-1}$)")
a2.set_ylabel("O$-$C (km s$^{-1}$)")
a2.set_xlabel("Orbital phase (P = 477.3 d, phase 0 at periastron)")
a1.set_xlim(-0.03, 1.03)
plt.setp(a1.get_xticklabels(), visible=False)
lim = np.max(np.abs(res) + s) * 1.05
a2.set_ylim(-lim, lim)
fig.savefig(__file__.replace("fig3.py", "fig3.png"), dpi=200, facecolor=SURF)
fig.savefig(__file__.replace("fig3.py", "fig3.pdf"), facecolor=SURF)
