"""Checks of the orbits from the individual Gaia DR4 positions.

Question: do the orbits of C (477 d) and of A (505 d) come out again when they are fitted
from the single-transit positions, and how often would noise alone give such a signal?

 1. New fit of the orbits of C (477 d) and A (505 d), with D as a control.
 2. False alarms: period search on the same grid in data without the long orbit, 4 noise models.
 3. Stability: parts of the data left out by time and by scan angle, other noise, other model terms.
 4. Held-out measurements: fit on a part, prediction of the rest (C, A, control D).

Inputs: ../check2/data/ast_C.csv, ast_D.csv, ast_A.csv (read through common.py).
Outputs: the printed report (saved as out/e1_astrometry.txt).
Run: from orbits_extra/: python scripts/e1_astrometry.py > out/e1_astrometry.txt
"""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2dist
from common import *

RNG = np.random.default_rng(20261204)
NSIM = 4000
PA_CD = 95.13                                   # direction C -> D on the sky, degrees

C = load_ast(f'{BASE}/check2/data/ast_C.csv'); D = load_ast(f'{BASE}/check2/data/ast_D.csv'); A = load_ast(f'{BASE}/check2/data/ast_A.csv')
STAR = dict(C=dict(D=C, acc=True, inner=None, orb=ORB_C),
            D=dict(D=D, acc=True, inner=None, orb=ORB_C),          # for D the orbit of C is tested
            A=dict(D=A, acc=False, inner=ORB_A_IN, orb=ORB_A_OUT))
SPAN = np.ptp(C['T'])
PS = period_grid(30, 2500, SPAN, 5)
TRIALS = trial_list(PS)


def model(s, idx, orb=None):
    M = base_cols(s['D'], idx, acc=s['acc'], inner=s['inner'])
    if orb is not None: M = np.c_[M, orbit_cols(s['D'], idx, orb['P'], orb['e'], orb['tp'])]
    return M


def refine(s, idx, sig, P0, e0, tp0):
    D = s['D']; B = base_cols(D, idx, acc=s['acc'], inner=s['inner'])
    def f(x):
        P, e, tp = x
        if not (0 <= e < 0.95 and 20 < P < 5000): return 1e12
        M = np.c_[B, orbit_cols(D, idx, P, e, tp)]
        return wls(M, D['W'][idx], sig)[2]
    best = None
    for e_start in (max(e0, 0.05), 0.3):
        r = minimize(f, [P0, e_start, tp0], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4, maxiter=4000))
        if best is None or r.fun < best.fun: best = r
    P, e, tp = best.x
    M = np.c_[B, orbit_cols(D, idx, P, e, tp)]
    p, cov, c2, _ = wls(M, D['W'][idx], sig)
    return dict(P=P, e=e, tp=tp, c2=c2, p=p, cov=cov, nb=B.shape[1])


def a0_err(p, cov, sl, n=3000):
    d = np.random.default_rng(1).multivariate_normal(p, cov, n)
    return np.std([a0_from_ABFG(*x[sl]) for x in d])


def scan(s, idx, sig):
    D = s['D']
    B = base_cols(D, idx, acc=s['acc'], inner=s['inner']) / sig[:, None]
    return Scanner(B, lambda P, e, tp: orbit_cols(D, idx, P, e, tp) / sig[:, None], TRIALS)


def top_peaks(g, n=4, sep=0.08):
    Pbest = np.array([TRIALS[k][0] for k in range(len(TRIALS))])
    gp = {}
    for k in range(len(TRIALS)):
        P = Pbest[k]; gp[P] = max(gp.get(P, 0), g[k])
    Ps = np.array(sorted(gp)); G = np.array([gp[P] for P in Ps])
    out = []
    for k in np.argsort(-G):
        if all(abs(np.log(Ps[k] / q)) > sep for q, _ in out): out.append((Ps[k], G[k]))
        if len(out) == n: break
    return out, Ps, G


print('=' * 100)
print('1. New fit of the orbits from the individual positions (one measurement per transit, CCDs AF1-AF9 with used_by_agis_al)')
FIT = {}
for nm in 'CAD':
    s = STAR[nm]; Dd = s['D']; idx = np.arange(len(Dd['W'])); o = s['orb']
    M = model(s, idx, o)
    j = jitter_for(M, Dd['W'][idx], Dd['E'][idx])
    sig = np.sqrt(Dd['E'] ** 2 + j ** 2)
    p, cov, c2o, _ = wls(M, Dd['W'], sig)
    _, _, c2n, _ = wls(model(s, idx), Dd['W'], sig)
    nb = M.shape[1] - 4
    a0 = a0_from_ABFG(*p[nb:]); inc = inc_from_ABFG(*p[nb:])
    FIT[nm] = dict(idx=idx, sig=sig, j=j, p=p, cov=cov, nb=nb)
    lab = {'C': 'C, orbit 477.31 d', 'A': 'A, outer orbit 504.82 d (inner 17.45 in the base model)', 'D': 'D, shape of the orbit of C (control)'}[nm]
    print(f'  {lab}: transits {len(idx)}, extra noise {j:.3f} mas; parallax {p[4]:.3f}; '
          f'semi-major axis {a0:.3f} ± {a0_err(p, cov, slice(nb, nb + 4)):.3f} mas, inclination {inc:.1f}°; chi-square without the orbit {c2n:.1f}, with the orbit {c2o:.1f}')
print(f'  Gaia: C semi-major axis {ORB_C["a0"]:.3f} ± {ORB_C["a0_err"]:.3f}, inclination {ORB_C["inc"]:.1f} ± {ORB_C["inc_err"]:.1f}; A semi-major axis {ORB_A_OUT["a0"]:.3f}, inclination {ORB_A_OUT["inc"]:.1f}')

print()
print('=' * 100)
print(f'2. False alarms. Grid: {len(PS)} periods from 30 to 2500 d (frequency step 1/(5·time span)), e = 0, 0.2, 0.4, 0.6,')
print(f'   16 times of periastron: {len(TRIALS)} trial orbits in all. The same grid for the real data and for every simulation.')
print('   Measure: the share of chi-square removed by the best orbit (R = gain / chi-square without the orbit). It does not depend on the choice of noise.')
print('   Noise models without the long orbit:')
print('     g  : normal noise with the transit errors and the extra noise;')
print('     p  : residuals of the model WITH the orbit, shuffled between transits;')
print('     s1 : the same residuals, the sign is flipped for whole groups of transits (gap longer than 1 d), order kept;')
print('     s7 : the same, groups with a gap longer than 7 d.')
SIMRES = {}
for nm in 'CAD':
    s = STAR[nm]; F = FIT[nm]; Dd = s['D']; idx = F['idx']; sig = F['sig']
    sc = scan(s, idx, sig)
    g_real, c2b = sc.gains(Dd['W'] / sig)
    peaks, Pu, Gu = top_peaks(g_real)
    R_real = g_real.max() / c2b
    # residuals of the model with the catalogue orbit (for D: with the orbit of C, which removes almost nothing)
    res_w = (Dd['W'] - model(s, idx, s['orb']) @ F['p']) / sig
    g1 = groups_by_gap(Dd['T'], 1.0); g7 = groups_by_gap(Dd['T'], 7.0)
    stats = {}
    for mode in ('g', 'p', 's1', 's7'):
        if mode == 'g': Y = RNG.normal(size=(len(idx), NSIM))
        elif mode == 'p': Y = np.stack([RNG.permutation(res_w) for _ in range(NSIM)], 1)
        else:
            gg = g1 if mode == 's1' else g7
            flips = RNG.choice([-1.0, 1.0], size=(gg.max() + 1, NSIM))
            Y = res_w[:, None] * flips[gg]
        Rmax, Gmax = [], []
        for k0 in range(0, NSIM, 250):
            G, C2b = sc.gains(Y[:, k0:k0 + 250])
            Gmax.append(G.max(0)); Rmax.append(G.max(0) / C2b)
        Gmax, Rmax = np.concatenate(Gmax), np.concatenate(Rmax)
        stats[mode] = (Rmax, Gmax)
    SIMRES[nm] = stats
    print()
    print(f'  {nm}: best periods in the real data: ' + '; '.join(f'{P:.1f} d (gain {G:.1f})' for P, G in peaks))
    print(f'     real data: R = {R_real:.3f}, gain {g_real.max():.1f} at a chi-square without the orbit of {c2b:.1f}; groups >1 d {g1.max() + 1}, >7 d {g7.max() + 1}')
    for mode in ('g', 'p', 's1', 's7'):
        Rm, Gm = stats[mode]
        n_ex = int((Rm >= R_real).sum())
        ub = 3.0 / NSIM if n_ex == 0 else None
        txt = f'{n_ex} of {NSIM}' + (f' (95 % upper limit: {100 * ub:.3f} %)' if ub else f' ({100 * n_ex / NSIM:.2f} %)')
        print(f'     {mode:3s}: R in simulations: median {np.median(Rm):.3f}, 99th percentile {np.percentile(Rm, 99):.3f}, maximum {Rm.max():.3f}; '
              f'not below the real one: {txt}')
    # tail for Gaussian noise: P(max < x) = F_chi2_4(x)^Neff
    Gm = stats['g'][1]
    q = np.linspace(0.5, 0.99, 50)
    xs = np.quantile(Gm, q)
    neff = np.median(np.log(q) / np.log(chi2dist.cdf(xs, 4)))
    fap = neff * chi2dist.sf(g_real.max(), 4)
    print(f'     tail of normal noise: number of independent trials about {neff:.0f}; probability of a gain of {g_real.max():.0f} by chance ~ {fap:.1e}')

print()
print('=' * 100)
print('3. Stability of the period and of the orbit size when parts of the data are left out and under other assumptions')


def best_free(s, idx, sig, Pwin):
    sc = Scanner(base_cols(s['D'], idx, acc=s['acc'], inner=s['inner']) / sig[idx][:, None],
                 lambda P, e, tp: orbit_cols(s['D'], idx, P, e, tp) / sig[idx][:, None], TRIALS)
    g, c2b = sc.gains(s['D']['W'][idx] / sig[idx])
    k = int(np.argmax(g)); P0, e0, tp0 = TRIALS[k]
    # best peak in a window around the expected period
    mask = np.array([Pwin[0] < tr[0] < Pwin[1] for tr in TRIALS])
    kw = int(np.argmax(np.where(mask, g, -1)))
    r = refine(s, idx, sig[idx], *TRIALS[kw])
    a0 = a0_from_ABFG(*r['p'][r['nb']:])
    return dict(Pglob=P0, Pw=r['P'], e=r['e'], a0=a0, gain=c2b - r['c2'], gain_glob=g[k], R=g[k] / c2b)


def fixed_shape(s, idx, sig):
    o = s['orb']; M = model(s, idx, o)
    p, cov, c2, _ = wls(M, s['D']['W'][idx], sig[idx]); nb = M.shape[1] - 4
    return a0_from_ABFG(*p[nb:]), a0_err(p, cov, slice(nb, nb + 4), 1500)


for nm, Pwin in (('C', (380, 600)), ('A', (400, 640))):
    s = STAR[nm]; F = FIT[nm]; Dd = s['D']; idx0 = F['idx']; sig = F['sig']
    print(f'  {nm}: (global best period over the whole grid | period in the window {Pwin[0]}-{Pwin[1]} d after refinement | semi-major axis with the catalogue shape)')
    rows = []
    order = np.argsort(Dd['T'][idx0]); blocks = np.array_split(idx0[order], 6)
    rows.append(('all transits', idx0))
    for b, blk in enumerate(blocks):
        rows.append((f'without block {b + 1} of 6 in time ({Dd["T"][blk].min() / 365.25 + 2017.5:.2f}-{Dd["T"][blk].max() / 365.25 + 2017.5:.2f})',
                     np.setdiff1d(idx0, blk)))
    rows.append(('first half in time', idx0[Dd['T'][idx0] < np.median(Dd['T'][idx0])]))
    rows.append(('second half in time', idx0[Dd['T'][idx0] >= np.median(Dd['T'][idx0])]))
    dang = np.abs(((Dd['TH'][idx0] - PA_CD) + 90) % 180 - 90)
    rows.append(('scan along the line C-D (angle < 45°)', idx0[dang < 45]))
    rows.append(('scan across the line C-D (angle ≥ 45°)', idx0[dang >= 45]))
    for q in range(4):
        lo = q * 45
        rows.append((f'without the scan-angle sector {lo}-{lo + 45}° (modulo 180)', idx0[~((Dd['TH'][idx0] % 180 >= lo) & (Dd['TH'][idx0] % 180 < lo + 45))]))
    for lab, ii in rows:
        r = best_free(s, ii, sig, Pwin); a0f, a0fe = fixed_shape(s, ii, sig)
        print(f'     {lab:58s} n={len(ii):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} d, e {r["e"]:.2f}, semi-major axis {r["a0"]:.2f} | {a0f:.2f} ± {a0fe:.2f} mas')
    # other noise
    for jj in (0.0, F['j'] * 2):
        sg = np.sqrt(Dd['E'] ** 2 + jj ** 2)
        r = best_free(s, idx0, sg, Pwin); a0f, a0fe = fixed_shape(s, idx0, sg)
        print(f'     {"extra noise " + f"{jj:.2f} mas instead of {F["j"]:.2f}":58s} n={len(idx0):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} d, e {r["e"]:.2f}, semi-major axis {r["a0"]:.2f} | {a0f:.2f} ± {a0fe:.2f} mas')
    sg = np.sqrt(Dd['E'] ** 2 + F['j'] ** 2)
    if nm == 'C':
        s2 = dict(s); s2['acc'] = False
        r = best_free(s2, idx0, sg, Pwin)
        print(f'     {"without the acceleration term":58s} n={len(idx0):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} d, e {r["e"]:.2f}, semi-major axis {r["a0"]:.2f} |')
    else:
        s2 = dict(s); s2['acc'] = True
        r = best_free(s2, idx0, sg, Pwin)
        print(f'     {"with the acceleration term":58s} n={len(idx0):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} d, e {r["e"]:.2f}, semi-major axis {r["a0"]:.2f} |')
    # all CCDs, including those not accepted by AGIS (the same transits)
    Dx = load_ast(f'{BASE}/check2/data/ast_{nm}.csv', 'all')
    tid_ok = np.isin(Dx['TID'], Dd['TID'])
    sx = dict(s); sx['D'] = Dx; ix = np.where(tid_ok)[0]
    Mx = model(sx, ix, s['orb']); jx = jitter_for(Mx, Dx['W'][ix], Dx['E'][ix]); sgx = np.sqrt(Dx['E'] ** 2 + jx ** 2)
    r = best_free(sx, ix, sgx, Pwin); a0f, a0fe = fixed_shape(sx, ix, sgx)
    print(f'     {"same transits, all CCDs (also those AGIS did not accept)":58s} n={len(ix):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} d, e {r["e"]:.2f}, semi-major axis {r["a0"]:.2f} | {a0f:.2f} ± {a0fe:.2f} mas')

print()
print('=' * 100)
print('4. Held-out measurements: fit on a part of the data, prediction of the rest')
print('   Measure: root mean square of the prediction error in mas (weighted) and the "excess" error above the noise sqrt(<r²> - <σ²>).')
print('   "Strict": the period and the shape of the orbit are searched again from the training part only (the whole grid 30-2500 d), without the Gaia catalogue.')


def predict(s, tr, te, sig, orb):
    Dd = s['D']
    if orb is None:
        M = model(s, tr); p, *_ = wls(M, Dd['W'][tr], sig[tr]); pr = model(s, te) @ p
    else:
        M = model(s, tr, orb); p, *_ = wls(M, Dd['W'][tr], sig[tr]); pr = model(s, te, orb) @ p
    r = Dd['W'][te] - pr
    w = 1 / sig[te] ** 2
    rms = np.sqrt((w * r ** 2).sum() / w.sum())
    exc = np.sqrt(max(np.mean(r ** 2) - np.mean(sig[te] ** 2), 0))
    return rms, exc


def strict_orbit(s, tr, sig):
    sc = Scanner(base_cols(s['D'], tr, acc=s['acc'], inner=s['inner']) / sig[tr][:, None],
                 lambda P, e, tp: orbit_cols(s['D'], tr, P, e, tp) / sig[tr][:, None], TRIALS)
    g, _ = sc.gains(s['D']['W'][tr] / sig[tr])
    r = refine(s, tr, sig[tr], *TRIALS[int(np.argmax(g))])
    return dict(P=r['P'], e=r['e'], tp=r['tp'])


for nm in 'CAD':
    s = STAR[nm]; F = FIT[nm]; Dd = s['D']; idx = F['idx']; sig = F['sig']
    order = idx[np.argsort(Dd['T'][idx])]
    splits = [('last 30 % in time', order[:int(0.7 * len(order))], order[int(0.7 * len(order)):]),
              ('first 30 % in time', order[int(0.3 * len(order)):], order[:int(0.3 * len(order))])]
    folds = np.array_split(order, 5)
    for k, fo in enumerate(folds):
        splits.append((f'block {k + 1} of 5 in time', np.setdiff1d(idx, fo), fo))
    tot = {'no': [], 'cat': [], 'strict': []}
    print(f'  {nm} ({"orbit of C on D: control" if nm == "D" else "its own orbit"}):')
    for lab, tr, te in splits:
        r0 = predict(s, tr, te, sig, None); r1 = predict(s, tr, te, sig, s['orb'])
        so = strict_orbit(s, tr, sig); r2 = predict(s, tr, te, sig, so)
        tot['no'].append(r0); tot['cat'].append(r1); tot['strict'].append(r2)
        print(f'     {lab:28s} (held out {len(te):2d}): without the orbit {r0[0]:6.3f} (excess {r0[1]:.3f}); Gaia shape {r1[0]:6.3f} ({r1[1]:.3f}); '
              f'strict {r2[0]:6.3f} ({r2[1]:.3f}), period found {so["P"]:.1f} d')
    m = {k: np.sqrt(np.mean([x[0] ** 2 for x in v[2:]])) for k, v in tot.items()}
    print(f'     total over 5 blocks: without the orbit {m["no"]:.3f} mas; with the Gaia shape {m["cat"]:.3f}; strict {m["strict"]:.3f}')
