"""Check 2: does the 477 d orbit of star C hold in the individual transits of Gaia DR4?

Question: if the orbit of C is fitted again from the single-transit positions, is it
still there, and can blended light from the neighbour D, the scan direction or chance
produce it?

Inputs (DataLink EPOCH_ASTROMETRY of Gaia DR4): data/ast_C.csv, data/ast_D.csv,
data/ast_A.csv.
Model, from the DR4 documentation, section CU3 4.5.1.2, equations 4.140-4.145:
  w = s*a + c*d,  s = sin(theta), c = cos(theta)
  a = a0 + t*pmra + B*X + G*Y + 1/2*ga*t^2;  d = d0 + t*pmdec + A*X + F*Y + 1/2*gd*t^2;
  plus parallax_factor_al * plx
  time tB = obs_time_tcb + obs_time_bary_corr, in years from J2017.5
For every transit the mean over the CCDs AF1-AF9 is taken (SM is not used, as ESA advises).
Steps (numbered as in the output): 1 the official orbit on these transits; 2 a new period
search; 3 the same fits on parts of the data; 4 the transits that Gaia rejected; 5 terms
tied to the scan angle; 6 star D; 7 false-alarm test by shuffling; 8 star A.
Outputs: the printed report (saved as check2_out.txt) and periodogram_C.txt.
Run: cd check2 && python check2_epoch_fit.py > check2_out.txt
"""
import csv, numpy as np
csv.field_size_limit(10**8)
J2010_JD, J2017_5_JD = 2455197.5, 2457936.875
PA_D = 95.13                      # direction C -> D, degrees (from the Gaia DR4 coordinates)

def arr(s):
    s = s.strip().strip('()')
    return np.array([float(x) if x.strip() not in ('NaN', 'null', '') else np.nan for x in s.split(',')]) if s else np.array([])

def load(path, only_used=True):
    D = dict(T=[], S=[], C=[], FW=[], W=[], E=[], MP=[], BL=[], USED=[], TID=[])
    for r in csv.DictReader(open(path)):
        w, e = arr(r['centroid_pos_al']), arr(r['centroid_pos_error_al'])
        th, t = np.radians(arr(r['scan_pos_angle'])), arr(r['obs_time_tcb'])
        used = np.array([x.strip().lower() == 'true' for x in r['used_by_agis_al'].strip('()').split(',')])
        k = np.zeros(len(w), bool); k[1:] = True
        k &= np.isfinite(w) & np.isfinite(e) & (np.abs(w) < 1e4)
        if only_used: k &= used
        if k.sum() < 3: continue
        tb = (np.nanmean(t[k]) + float(r['obs_time_bary_corr'])) / 1e9 / 86400 + J2010_JD
        wt = 1 / e[k] ** 2
        D['W'].append((w[k] * wt).sum() / wt.sum())
        D['E'].append(max(np.sqrt(1 / wt.sum()), np.std(w[k], ddof=1) / np.sqrt(k.sum())))
        D['T'].append((tb - J2017_5_JD) / 365.25)
        D['S'].append(np.sin(np.nanmean(th[k]))); D['C'].append(np.cos(np.nanmean(th[k])))
        D['FW'].append(float(r['parallax_factor_al']))
        D['MP'].append(r['multipeak'].strip().lower() == 'true'); D['BL'].append(r['blended'].strip().lower() == 'true')
        D['USED'].append(used[1:].any()); D['TID'].append(int(r['transit_id']))
    D = {k: np.array(v) for k, v in D.items()}
    D['TH'] = np.degrees(np.arctan2(D['S'], D['C']))
    return D

def kepler_xy(tyr, P, e, tp):
    M = 2 * np.pi * ((tyr * 365.25 - tp) / P)
    E = M.copy()
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)

def design(D, idx, orbits=(), acc=True, harm=False):
    t, s, c = D['T'][idx], D['S'][idx], D['C'][idx]
    cols = [s, c, t * s, t * c, D['FW'][idx]]
    if acc: cols += [0.5 * t * t * s, 0.5 * t * t * c]
    if harm:
        th = np.radians(D['TH'][idx]); cols += [np.cos(2 * th), np.sin(2 * th), np.cos(3 * th), np.sin(3 * th)]
    for (P, e, tp) in orbits:
        X, Y = kepler_xy(t, P, e, tp); cols += [X * c, X * s, Y * c, Y * s]      # A, B, F, G
    return np.array(cols).T

def fit(D, idx, jit, **kw):
    M = design(D, idx, **kw); sig = np.sqrt(D['E'][idx] ** 2 + jit ** 2)
    Mw, yw = M / sig[:, None], D['W'][idx] / sig
    p, *_ = np.linalg.lstsq(Mw, yw, rcond=None)
    return p, np.linalg.pinv(Mw.T @ Mw), ((yw - Mw @ p) ** 2).sum()

def a0_of(p):
    A, B, F, G = p[:4]
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    return np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))

def a0_err(p, cov, sl):
    d = np.random.default_rng(1).multivariate_normal(p, cov, 2000)
    return np.std([a0_of(x[sl]) for x in d])

def jit_for(D, idx, **kw):
    lo, hi = 0.0, 5.0
    for _ in range(40):
        j = (lo + hi) / 2; _, _, c2 = fit(D, idx, j, **kw)
        lo, hi = (j, hi) if c2 / (len(idx) - design(D, idx, **kw).shape[1]) > 1 else (lo, j)
    return j

def best_orbit(D, idx, jit, Ps, extra=(), harm=False, es=(0.0, 0.2, 0.4, 0.6), ntp=16):
    best = np.full(len(Ps), np.inf); arg = [None] * len(Ps)
    for i, P in enumerate(Ps):
        for e in es:
            for tp in np.linspace(0, P, ntp, endpoint=False):
                _, _, c2 = fit(D, idx, jit, orbits=list(extra) + [(P, e, tp)], harm=harm)
                if c2 < best[i]: best[i], arg[i] = c2, (P, e, tp)
    return best, arg

def refine(D, idx, jit, P0, e0, tp0, extra=(), harm=False, span=0.03):
    b = (np.inf, None)
    for P in np.linspace(P0 * (1 - span), P0 * (1 + span), 31):
        for e in np.linspace(max(0, e0 - 0.2), min(0.8, e0 + 0.2), 9):
            for tp in np.linspace(tp0 - P / 12, tp0 + P / 12, 13):
                _, _, c2 = fit(D, idx, jit, orbits=list(extra) + [(P, e, tp)], harm=harm)
                if c2 < b[0]: b = (c2, (P, e, tp))
    return b

Ps = np.exp(np.linspace(np.log(60), np.log(2500), 260))
OFF_C = (477.30875, 0.21221, 217.902)
C = load('data/ast_C.csv'); nC = len(C['W']); ALL = np.arange(nC)
print(f'C: transits with accepted CCDs {nC}; of them with two peaks {C["MP"].sum()}, blended {C["BL"].sum()}')
JIT = jit_for(C, ALL, orbits=[OFF_C])

print()
print('1. Official orbit of C (P 477.31, e 0.212, a0 3.035 mas) on our transits')
p, cov, c2o = fit(C, ALL, JIT, orbits=[OFF_C]); _, _, c2n = fit(C, ALL, JIT)
print(f'   extra noise {JIT:.3f} mas per transit; parallax {p[4]:.3f} (Gaia 17.680); a0 {a0_of(p[7:]):.3f} ± {a0_err(p, cov, slice(7, 11)):.3f} mas')
print(f'   A,B,F,G ours {np.round(p[7:], 3)}; Gaia (0.488, 1.689, -1.936, -1.735)')
print(f'   chi-square without the orbit {c2n:.1f}, with the orbit {c2o:.1f}')

print()
print('2. New period search, all accepted transits of C (model with acceleration)')
best, arg = best_orbit(C, ALL, JIT, Ps, ntp=24)
seen = []
for i in np.argsort(best):
    if all(abs(np.log(Ps[i] / q)) > 0.08 for q in seen):
        seen.append(Ps[i]); print(f'   P {Ps[i]:7.1f} d: chi-square {best[i]:.1f}')
    if len(seen) == 4: break
for P in (477.31, 504.82):
    c2, (Pb, eb, tb) = refine(C, ALL, JIT, P, 0.2, 0.0, span=0.002)
    c2b, _ = min((refine(C, ALL, JIT, P, e0, t0, span=0.002) for e0 in (0.2, 0.45) for t0 in np.linspace(0, P, 6, endpoint=False)), key=lambda z: z[0])
    print(f'   with the period fixed at {P} d the best chi-square is {c2b:.1f}')
np.savetxt('periodogram_C.txt', np.c_[Ps, best], fmt='%.3f', header='P_days chi2')

def subset(D, name, idx, jit):
    b, a = best_orbit(D, idx, jit, Ps)
    i = int(np.argmin(b)); c2r, orb = refine(D, idx, jit, *a[i])
    p, cov, _ = fit(D, idx, jit, orbits=[orb]); _, _, c2n = fit(D, idx, jit)
    pf, covf, c2f = fit(D, idx, jit, orbits=[OFF_C])
    print(f'   {name}: transits {len(idx)}; best period {orb[0]:.1f} d, a0 {a0_of(p[7:]):.2f} mas, gain {c2n - c2r:.0f};'
          f' with the Gaia period a0 {a0_of(pf[7:]):.2f} ± {a0_err(pf, covf, slice(7, 11)):.2f}, gain {c2n - c2f:.0f}')

print()
print('3. The same fits on parts of the data of C')
dang = np.abs(((C['TH'] - PA_D) + 90) % 180 - 90)
subset(C, 'scan along the line C-D (angle below 45°)', np.where(dang < 45)[0], JIT)
subset(C, 'scan across the line C-D (angle from 45°)', np.where(dang >= 45)[0], JIT)
h = np.median(C['T'])
subset(C, 'first half in time', np.where(C['T'] < h)[0], JIT)
subset(C, 'second half in time', np.where(C['T'] >= h)[0], JIT)

print()
print('4. Held-out check: the transits that Gaia rejected (blended), against the orbit from the accepted ones')
Cx = load('data/ast_C.csv', only_used=False)
held = np.where(~Cx['USED'])[0]; usedx = np.where(Cx['USED'])[0]
pa, _, _ = fit(Cx, usedx, JIT, orbits=[OFF_C]); pn, _, _ = fit(Cx, usedx, JIT)
r_orb = Cx['W'][held] - design(Cx, held, orbits=[OFF_C]) @ pa
r_no = Cx['W'][held] - design(Cx, held) @ pn
print(f'   rejected transits {len(held)}; scatter of the residuals without the orbit {np.std(r_no):.2f} mas, with the orbit {np.std(r_orb):.2f} mas')
print(f'   median absolute residual: without the orbit {np.median(np.abs(r_no)):.2f}, with the orbit {np.median(np.abs(r_orb)):.2f} mas')

print()
print('5. A fake signal from the neighbour: terms tied to the scan angle are added (harmonics 2 and 3)')
bh, ah = best_orbit(C, ALL, JIT, Ps, harm=True)
i = int(np.argmin(bh)); c2h, orb = refine(C, ALL, JIT, *ah[i], harm=True)
ph, covh, _ = fit(C, ALL, JIT, orbits=[orb], harm=True); _, _, c2hn = fit(C, ALL, JIT, harm=True)
print(f'   best period {orb[0]:.1f} d, a0 {a0_of(ph[11:]):.2f} mas; gain over "harmonics only" {c2hn - c2h:.0f}; the harmonics alone give {c2n - c2hn:.0f}')

print()
print('6. Star D: does it show the same wobble (a fake signal from blended light would look like this)')
Dd = load('data/ast_D.csv'); iD = np.arange(len(Dd['W']))
JD = jit_for(Dd, iD)
pD, covD, c2Dn = fit(Dd, iD, JD); pDo, covDo, c2Do = fit(Dd, iD, JD, orbits=[OFF_C])
bD, aD = best_orbit(Dd, iD, JD, Ps); iDm = int(np.argmin(bD))
print(f'   D: transits {len(iD)}, extra noise {JD:.2f} mas; with the period 477.31 a0 {a0_of(pDo[7:]):.2f} ± {a0_err(pDo, covDo, slice(7, 11)):.2f} mas, gain {c2Dn - c2Do:.1f} for 4 parameters')
print(f'   best period of D {Ps[iDm]:.1f} d, gain {c2Dn - bD[iDm]:.1f}')
# shared transits of C and D: are their deviations correlated
common, ic, idd = np.intersect1d(C['TID'], Dd['TID'], return_indices=True)
pc0, _, _ = fit(C, ALL, JIT)
rc = (C['W'] - design(C, ALL) @ pc0)[ic]
rd = (Dd['W'] - design(Dd, iD) @ pD)[idd]
orbC = (design(C, ALL, orbits=[OFF_C]) @ p - design(C, ALL) @ p[:7])[ic]
print(f'   shared transits {len(common)}; correlation of the deviations of C and D (without the orbit): r = {np.corrcoef(rc, rd)[0, 1]:+.2f}')
print(f'   correlation of the deviations of D with the orbit of C: r = {np.corrcoef(orbC, rd)[0, 1]:+.2f} (a fake signal from blending would give a clearly negative one)')
k = np.polyfit(orbC, rd, 1)[0]
print(f'   deviation of D per 1 mas of the wobble of C: {k:+.2f} mas')

print()
print('7. False alarm: the residuals of the model without an orbit are shuffled between the transits of C, 200 times')
p0, _, _ = fit(C, ALL, JIT)
resid = C['W'] - design(C, ALL) @ p0
rng = np.random.default_rng(20261204); Wsave = C['W'].copy(); gains = []
Pq = np.exp(np.linspace(np.log(60), np.log(2500), 70))
for _ in range(200):
    C['W'] = design(C, ALL) @ p0 + rng.permutation(resid)
    _, _, cn = fit(C, ALL, JIT); b, _ = best_orbit(C, ALL, JIT, Pq, es=(0.0, 0.3), ntp=8)
    gains.append(cn - b.min())
C['W'] = Wsave
print(f'   real gain {c2n - best.min():.0f}; in shuffled data the maximum is {max(gains):.0f}, the 99th percentile {np.percentile(gains, 99):.0f}')

print()
print('8. Star A: is this the same failure (505 against 477 d)')
A = load('data/ast_A.csv'); iA = np.arange(len(A['W']))
OFF_A_IN = (17.44683, 0.38928, 2.98653); OFF_A_OUT = (504.81964, 0.44237, -24.2138)
JA = jit_for(A, iA, orbits=[OFF_A_IN, OFF_A_OUT])
pA, covA, c2A = fit(A, iA, JA, orbits=[OFF_A_IN, OFF_A_OUT])
print(f'   A: transits {len(iA)}, noise {JA:.3f} mas; outer orbit a0 {a0_of(pA[11:15]):.2f} mas (Gaia 4.02), inner {a0_of(pA[7:11]):.2f} (Gaia 0.39)')
for P in (477.31, 504.82):
    c2b = min(refine(A, iA, JA, P, e0, t0, extra=[OFF_A_IN], span=0.002)[0] for e0 in (0.2, 0.45) for t0 in np.linspace(0, P, 6, endpoint=False))
    print(f'   for A with the outer period fixed at {P} d the best chi-square is {c2b:.1f}')
bA, aA = best_orbit(A, iA, JA, Ps, extra=[OFF_A_IN], ntp=12); iAm = int(np.argmin(bA))
print(f'   new search for the outer period of A: best {Ps[iAm]:.1f} d')
# do the moments coincide: phases of the two orbits on the observation dates
print(f'   shared transits of A and C: {len(np.intersect1d(A["TID"], C["TID"]))} (the numbers differ but the times are close: see recheck/astrometry_out.txt, 85 of 93 transits of C have a transit of A within 5.45 s)')
