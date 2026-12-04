"""Check 2, step 3: where does the 85 d peak in the radial velocities of star C come from?

Question: is the 85 d peak a second signal, or an echo of the 477 d orbit produced by
the dates of the observations?

Inputs: data/rvs_C.csv (EPOCH_PARAMETERS_RVS_SINGLE of star C, Gaia DR4), only rows
with rv_validity_flag = true.
Steps: fit the Gaia orbit with the phase fixed from the positions; periodogram of the raw
velocities and of the residuals; response of a pure 477 d sine wave at the same dates;
shuffling test for the strongest residual peak; comparison with the GALAH DR4 velocity
of 2014.
Outputs: the printed report (saved as check2_rv85_out.txt).
Run: cd check2 && python check2_rv85.py > check2_rv85_out.txt
"""
import csv, numpy as np
R = [x for x in csv.DictReader(open('data/rvs_C.csv')) if x['rv_validity_flag'] == 'true']
t = np.array([float(x['obs_time_rv']) for x in R])                      # BJD TCB - 2455197.5
v = np.array([float(x['radial_velocity']) for x in R]); s = np.array([float(x['radial_velocity_error']) for x in R])
P, e, om, TP = 477.30875, 0.21220822, np.radians(57.666378), 2739.375 + 217.90197   # Gaia orbit, periastron counted from J2017.5

def kep(tt, P=P, e=e, om=om, tp=TP):
    M = 2 * np.pi * (tt - tp) / P; E = M.copy()
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return np.cos(nu + om) + e * np.cos(om)

def wls(X, y, w):
    W = np.sqrt(w); b, *_ = np.linalg.lstsq(X * W[:, None], y * W, rcond=None); return b, np.sum(w * (y - X @ b) ** 2)

def power(tt, y, w, periods):
    out = []
    for p in periods:
        X = np.column_stack([np.ones_like(tt), np.cos(2 * np.pi * tt / p), np.sin(2 * np.pi * tt / p)])
        _, c0 = wls(X[:, :1], y, w); _, c = wls(X, y, w); out.append(c0 - c)
    return np.array(out)

def top(periods, pw, k=4):
    seen = []
    for i in np.argsort(pw)[::-1]:
        if all(abs(periods[i] - q) / q > 0.05 for q in seen): seen.append(periods[i])
        if len(seen) == k: break
    return seen

w = 1 / s ** 2; per = np.linspace(20, 2000, 6000)
print(f'Velocities: {len(t)}, over {np.ptp(t):.0f} d; median error {np.median(s):.2f} km/s')
b, c_orb = wls(np.column_stack([np.ones_like(t), kep(t)]), v, w); _, c0 = wls(np.ones((len(t), 1)), v, w)
print(f'Gaia orbit with the phase from the positions: K {b[1]:.2f} km/s, chi-square gain {c0 - c_orb:.1f}')
pw = power(t, v, w, per)
print('Peaks in the raw velocities, d:', np.round(top(per, pw), 1), f'(gain at 85: {pw[np.argmin(abs(per - 85.4))]:.1f})')
r = v - np.column_stack([np.ones_like(t), kep(t)]) @ b
pr = power(t, r, w, per)
print('Peaks after subtracting the 477 d orbit:', np.round(top(per, pr), 1), f'(gain at 85: {pr[np.argmin(abs(per - 85.4))]:.1f})')
# window of the observations: at which periods the placing of the dates itself responds
win = power(t, np.sin(2 * np.pi * t / P) * 10, np.ones_like(t), per)
print('Where a pure 477 d sine wave responds at these dates:', np.round(top(per, win), 1))
# how much the 85 d peak stands out: the residuals are shuffled
rng = np.random.default_rng(20261204); mx = []
for _ in range(2000):
    i = rng.permutation(len(t)); mx.append(power(t, r[i], w[i], per[::6]).max())
real = pr.max()
print(f'Strongest peak of the residuals {real:.1f}; in shuffled data one this strong or stronger in {np.mean(np.array(mx) >= real):.1%} of cases')

# Another instrument: the spectrum of C in GALAH DR4 (2014-04-12, MJD 56759.47), RV 18.06 ± 0.26 (allstar), 17.52 ± 0.30 (single spectrum)
tg = 56759.47 + 2400000.5 - 2455197.5
pred = b[0] + b[1] * kep(np.array([tg]))[0]
rng2 = np.random.default_rng(7); sims = []
cov = np.linalg.inv((np.column_stack([np.ones_like(t), kep(t)]) * np.sqrt(w)[:, None]).T @ (np.column_stack([np.ones_like(t), kep(t)]) * np.sqrt(w)[:, None]))
for _ in range(4000):
    Pp = rng2.normal(P, 1.517); ee = min(max(rng2.normal(e, 0.054), 0), 0.9); oo = rng2.normal(om, np.radians(20.4)); tpp = rng2.normal(TP, 25.85)
    bb = rng2.multivariate_normal(b, cov)
    sims.append(bb[0] + bb[1] * kep(np.array([tg]), Pp, ee, oo, tpp)[0])
sims = np.array(sims)
print(f'GALAH 2014: the orbit predicts {pred:.1f} km/s (spread {np.percentile(sims, 16):.1f} to {np.percentile(sims, 84):.1f}), Gaia mean {b[0]:.1f}; measured 17.5 to 18.1')
print(f'   orbit at the GALAH date (from {sims.min():.1f} to {sims.max():.1f}); share of predictions above 17.0: {np.mean(sims > 17.0):.0%}')
