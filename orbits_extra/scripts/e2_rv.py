"""Checks of the orbits from the Gaia DR4 radial velocities.

Question: do the radial velocities, taken alone, show the outer orbit of A (about 505 d)
and the orbit of C (477 d), with the size that the positions predict?

 A: 23 transits with two sets of lines + 11 with a blended line; the outer orbit of ~505 d is searched.
 C: 43 single velocities (the light of D is in the spectrograph window); the 477 d orbit.
 1. Prediction from the positions without fitting: the velocity curve that the Gaia orbit gives
    if the lines weigh as the light.
 2. False alarms of a period search from the velocities alone (one grid for the data and the
    simulations, 4 noise models).
 3. Stability of the amplitude K: selections of lines, noise, labels, parts left out.
 4. Held-out measurements: K from a part of the data, prediction of the rest.

Inputs: ../check2/data/rvs_C.csv, ../check3/data/rvs_A_double.csv, rvs_A_single.csv
(read through common.py).
Outputs: the printed report (saved as out/e2_rv.txt).
Run: from orbits_extra/: python scripts/e2_rv.py > out/e2_rv.txt
"""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2dist
from common import *

RNG = np.random.default_rng(4415)
NSIM = 4000
KMS = 4.740470446


def k_phot(orb):
    """K of the centre of light from the positions, if the lines weigh as the light in the G band: 2π a0/plx sin i / (P sqrt(1-e²))."""
    a1 = orb['a0'] / orb['plx']
    return 2 * np.pi * a1 * np.sin(np.radians(orb['inc'])) / (orb['P'] / 365.25 * np.sqrt(1 - orb['e'] ** 2)) * KMS


# ---------------------------------------------------------------- data of A
RA = load_rv_A()
td, ts = RA['td'], RA['ts']
nd, ns = len(td), len(ts)
fin_d = rv_f(td, SB2_A['P'], SB2_A['e'], SB2_A['tp'], SB2_A['w'])
fin_s = rv_f(ts, SB2_A['P'], SB2_A['e'], SB2_A['tp'], SB2_A['w'])
# line labels: from the inner Gaia orbit (without any outer orbit)
p1 = SB2_A['g'] + SB2_A['K1'] * fin_d; p2 = SB2_A['g'] - SB2_A['K2'] * fin_d
SWAP = (np.abs(RA['vb'] - p1) + np.abs(RA['va'] - p2)) < (np.abs(RA['va'] - p1) + np.abs(RA['vb'] - p2))
V1 = np.where(SWAP, RA['vb'], RA['va']); E1 = np.where(SWAP, RA['eb'], RA['ea'])
V2 = np.where(SWAP, RA['va'], RA['vb']); E2 = np.where(SWAP, RA['ea'], RA['eb'])


def A_design(fo_d, fo_s, use=('d', 's')):
    """Columns: g, K1, K2, c, then the outer orbit (fo_*: (n, m))."""
    m = fo_d.shape[1] if fo_d is not None else 0
    blocks, y, e, kind, tt = [], [], [], [], []
    z = np.zeros
    if 'd' in use:
        blocks.append(np.c_[np.ones(nd), fin_d, z(nd), z(nd)] if m == 0 else np.c_[np.ones(nd), fin_d, z(nd), z(nd), fo_d])
        blocks.append(np.c_[np.ones(nd), z(nd), -fin_d, z(nd)] if m == 0 else np.c_[np.ones(nd), z(nd), -fin_d, z(nd), fo_d])
        y += [V1, V2]; e += [E1, E2]; kind += [np.zeros(nd), np.zeros(nd)]; tt += [td, td]
    if 's' in use:
        blocks.append(np.c_[np.ones(ns), z(ns), z(ns), fin_s] if m == 0 else np.c_[np.ones(ns), z(ns), z(ns), fin_s, fo_s])
        y.append(RA['vs']); e.append(RA['es']); kind.append(np.ones(ns)); tt.append(ts)
    M = np.vstack(blocks); keep = np.abs(M).sum(0) > 0
    return M[:, keep], np.concatenate(y), np.concatenate(e), np.concatenate(kind).astype(int), np.concatenate(tt)


def ml_jitter(M, y, e, kind, jmin=(0.0, 0.0)):
    def nll(x):
        j = np.abs(x) + np.array(jmin); s = np.sqrt(e ** 2 + j[kind] ** 2)
        _, _, c2, _ = wls(M, y, s); return 0.5 * c2 + np.log(s).sum()
    r = minimize(nll, [2.0, 1.0], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-5))
    j = np.abs(r.x) + np.array(jmin)
    return j, r.fun


def profile_K(Mb, fo, y, e, kind, jmin=(0.0, 0.0)):
    """K from the profile likelihood: at every K the group noises and the other parameters are fitted again.
    Returns K, the 68 % interval (lnL drops by 0.5), the noises, 2ΔlnL against the model without the outer orbit."""
    M = np.c_[Mb, fo]
    j1, nll1 = ml_jitter(M, y, e, kind, jmin)
    s = np.sqrt(e ** 2 + j1[kind] ** 2); p, *_ = wls(M, y, s); K0 = p[-1]
    _, nll0 = ml_jitter(Mb, y, e, kind, jmin)
    def prof(K): return ml_jitter(Mb, y - K * fo, e, kind, jmin)[1]
    grid = K0 + np.linspace(-6, 6, 121)
    L = np.array([prof(K) for K in grid]); Lmin = min(L.min(), nll1)
    ok = grid[L - Lmin <= 0.5]
    lo, hi = (ok.min(), ok.max()) if len(ok) else (np.nan, np.nan)
    return K0, (lo, hi), j1, 2 * (nll0 - nll1)


def fo_shape(t, orb):
    return rv_f(t, orb['P'], orb['e'], orb['tp'], orb['w'])[:, None]


print('=' * 100)
print('A. Velocities of the pair Aa1+Aa2')
print(f'  measurements: with two lines {nd} (two velocities each), with a blended line {ns}; time span {np.ptp(np.r_[td, ts]):.0f} d')
print(f'  line labels from the inner Gaia orbit (without the outer one): swapped {SWAP.sum()} of {nd} relative to the published order; '
      f'the Gaia flag is_reordered is set for {RA["reord"].sum()}; agreement of these swaps with the flag: {(SWAP == RA["reord"]).sum()} of {nd}')

print()
print('1. Prediction from the positions without fitting the velocities')
KA = k_phot(ORB_A_OUT)
print(f'  K of the centre of light of the pair from the Gaia orbit (a0 {ORB_A_OUT["a0"]:.3f} mas, inclination {ORB_A_OUT["inc"]:.1f}°) = {KA:.2f} km/s, '
      'if the lines weigh as the light in the G band (then K does not depend on the masses).')
M0, y0, e0, k0, t0 = A_design(None, None)
jA, _ = ml_jitter(M0, y0, e0, k0)
sA = np.sqrt(e0 ** 2 + jA[k0] ** 2)
_, _, c2_0, _ = wls(M0, y0, sA)
for sgn in (+1, -1):
    fo = fo_shape(t0, ORB_A_OUT)[:, 0] * KA * sgn
    _, _, c2s, _ = wls(M0, y0 - fo, sA)
    print(f'  sign {"+" if sgn > 0 else "-"}: chi-square {c2s:.1f} against {c2_0:.1f} without the outer orbit (likelihood noise without the outer orbit: '
          f'two-line transits {jA[0]:.2f}, blended line {jA[1]:.2f} km/s)')
Mk = np.c_[M0, fo_shape(t0, ORB_A_OUT)]
pk, ck, c2k, _ = wls(Mk, y0, sA)
print(f'  K free with the same shape: {pk[-1]:+.2f} ± {np.sqrt(ck[-1, -1]):.2f} km/s, chi-square {c2k:.1f}')

print()
print('2. False alarms: search for the outer period from the velocities of A alone')
SPAN_A = np.ptp(np.r_[td, ts])
PS = period_grid(30, 2500, SPAN_A, 5)
TR = trial_list(PS, es=(0.0, 0.2, 0.4, 0.6), ntp=12)
print(f'  grid of {len(PS)} periods 30-2500 d, e 0/0.2/0.4/0.6, 12 times of periastron: {len(TR)} trial orbits; ω is free (two linear columns)')


def A_trial_cols(P, e, tp):
    return np.r_[rv_cols(td, P, e, tp), rv_cols(td, P, e, tp), rv_cols(ts, P, e, tp)]


scA = Scanner(M0 / sA[:, None], lambda P, e, tp: A_trial_cols(P, e, tp) / sA[:, None], TR)
gA, cbA = scA.gains(y0 / sA)


def peaks_of(g, TRl, n=5, sep=0.06):
    best = {}
    for k, tr in enumerate(TRl): best[tr[0]] = max(best.get(tr[0], 0), g[k])
    Ps = np.array(sorted(best)); G = np.array([best[p] for p in Ps]); out = []
    for k in np.argsort(-G):
        if all(abs(np.log(Ps[k] / q)) > sep for q, _ in out): out.append((Ps[k], G[k]))
        if len(out) == n: break
    return out


pkA = peaks_of(gA, TR)
print('  best periods: ' + '; '.join(f'{P:.1f} d ({G:.1f})' for P, G in pkA))
# residuals of the model with the outer orbit of the Gaia shape -> noise without a signal
resA = (y0 - Mk @ pk) / sA
grp1 = groups_by_gap(t0, 1.0); grp7 = groups_by_gap(t0, 7.0)


def sim_table(sc, Mnull, sig, res_w, g1, g7, g_real, c2b_real, label):
    R_real = g_real.max() / c2b_real
    print(f'  {label}: real data R = {R_real:.3f} (gain {g_real.max():.1f} of {c2b_real:.1f})')
    out = {}
    for mode in ('g', 'p', 's1', 's7'):
        if mode == 'g': Y = RNG.normal(size=(len(sig), NSIM))
        elif mode == 'p': Y = np.stack([RNG.permutation(res_w) for _ in range(NSIM)], 1)
        else:
            gg = g1 if mode == 's1' else g7
            Y = res_w[:, None] * RNG.choice([-1.0, 1.0], size=(gg.max() + 1, NSIM))[gg]
        R, Gm = [], []
        for a in range(0, NSIM, 250):
            G, C2 = sc.gains(Y[:, a:a + 250]); Gm.append(G.max(0)); R.append(G.max(0) / C2)
        R, Gm = np.concatenate(R), np.concatenate(Gm)
        n_ex = int((R >= R_real).sum())
        txt = f'{n_ex} of {NSIM}' + (f' (95 % upper limit: {300 / NSIM:.3f} %)' if n_ex == 0 else f' ({100 * n_ex / NSIM:.2f} %)')
        print(f'     {mode:3s}: R median {np.median(R):.3f}, 99th percentile {np.percentile(R, 99):.3f}, maximum {R.max():.3f}; not below the real one: {txt}')
        out[mode] = (R, Gm)
    return out


simA = sim_table(scA, M0, sA, resA, grp1, grp7, gA, cbA, 'A, whole search')
# the peak near 505 d: how often noise gives such a gain anywhere
k505 = [k for k, tr in enumerate(TR) if 470 < tr[0] < 545]
print(f'  gain in the window 470-545 d: {gA[k505].max():.1f}; strongest outside the window: {np.max(np.delete(gA, k505)):.1f}')

print()
print('3. Stability of K of the outer orbit of A (shape and phase from the Gaia positions, sign free)')


def K_variant(use=('d', 's'), jmin=(0.0, 0.0), mask_d=None, mask_s=None, single_extraction=False, labels='model'):
    global V1, V2, E1, E2
    sv = (V1, V2, E1, E2)
    if labels == 'gaia':
        V1, V2, E1, E2 = RA['va'], RA['vb'], RA['ea'], RA['eb']
    try:
        if single_extraction:
            # velocities extracted as for a single star: 23 from the table of pairs + 11 blended
            t = np.r_[td, ts]; y = np.r_[RA['vsd'], RA['vs']]; e = np.r_[RA['esd'], RA['es']]
            fi = np.r_[fin_d, fin_s]; M = np.c_[np.ones(len(t)), fi, fo_shape(t, ORB_A_OUT)]
            kind = np.zeros(len(t), int)
        else:
            M, y, e, kind, t = A_design(fo_shape(td, ORB_A_OUT), fo_shape(ts, ORB_A_OUT), use)
        keep = np.ones(len(y), bool)
        if mask_d is not None and not single_extraction and 'd' in use:
            keep[:2 * nd] = np.r_[mask_d, mask_d]
        if mask_s is not None and not single_extraction and 's' in use:
            keep[-ns:] = mask_s
        M, y, e, kind = M[keep], y[keep], e[keep], kind[keep]
        M = M[:, np.abs(M).sum(0) > 0]
        return profile_K(M[:, :-1], M[:, -1], y, e, kind, jmin) + (keep.sum(),)
    finally:
        V1, V2, E1, E2 = sv


rows = [('all 34 transits (57 velocities), labels by the inner orbit', {}),
        ('labels as published by Gaia (no swaps)', dict(labels='gaia')),
        ('only the 23 transits with two lines', dict(use=('d',))),
        ('only the 11 blended lines', dict(use=('s',))),
        ('noise of the blended line at least 1 km/s', dict(jmin=(0.0, 1.0))),
        ('noise of both groups at least 1 km/s', dict(jmin=(1.0, 1.0))),
        ('34 velocities extracted as for a single star', dict(single_extraction=True))]
order_all = np.argsort(np.r_[td, ts]); tall = np.r_[td, ts]
edges = np.quantile(tall, np.linspace(0, 1, 7))
for b in range(6):
    lo, hi = edges[b], edges[b + 1] + (1e-6 if b == 5 else 0)
    md = ~((td >= lo) & (td < hi)); ms = ~((ts >= lo) & (ts < hi))
    rows.append((f'without block {b + 1} of 6 in time', dict(mask_d=md, mask_s=ms)))
# without the most precise blended measurement
ms = np.ones(ns, bool); ms[np.argmin(RA['es'])] = False
rows.append((f'without the most precise blended measurement (error {RA["es"].min():.2f})', dict(mask_s=ms)))
print('  K and the 68 % interval from the profile likelihood (the group noises are fitted again at every K); 2ΔlnL against the model without the outer orbit')
for lab, kw in rows:
    K, (lo, hi), j, d2, n = K_variant(**kw)
    print(f'  {lab:58s} velocities {n:2d}: K {K:+.2f} km/s [{lo:+.2f} .. {hi:+.2f}]; noise {j[0]:.2f}/{j[1]:.2f}; 2ΔlnL {d2:.1f}')

print()
print('4. Held-out measurements of A: K and γ from a part, prediction of the rest (shape from the positions)')


def holdout_A(test_mask_t):
    M, y, e, kind, t = A_design(fo_shape(td, ORB_A_OUT), fo_shape(ts, ORB_A_OUT))
    te = test_mask_t(t); tr = ~te
    j, _ = ml_jitter(M[tr], y[tr], e[tr], kind[tr]); s = np.sqrt(e ** 2 + j[kind] ** 2)
    out = []
    for withK in (False, True):
        Mm = M if withK else M[:, :-1]
        p, *_ = wls(Mm[tr], y[tr], s[tr]); r = y[te] - Mm[te] @ p
        out.append((np.sqrt(np.mean(r ** 2)), ((r / s[te]) ** 2).sum()))
    return out, te.sum()


for b in range(5):
    q = np.quantile(tall, [b / 5, (b + 1) / 5])
    (r0, r1), n = holdout_A(lambda t: (t >= q[0]) & (t <= q[1]))
    print(f'  block {b + 1} of 5 (held out {n} velocities): root mean square error without the outer orbit {r0[0]:.2f} km/s (chi-square {r0[1]:.1f}), '
          f'with the outer one {r1[0]:.2f} ({r1[1]:.1f})')

# ---------------------------------------------------------------- C
print()
print('=' * 100)
print('C. Velocities of C (the spectrograph window includes D)')
tc, vc, ec, rowsC = load_rv_C()
bit56 = np.array([(int(r['radial_velocity_status']) >> 56) & 1 for r in rowsC]).astype(bool)
print(f'  velocities {len(tc)}; of them with bit 56 in radial_velocity_status (mark of the separation of a neighbouring spectrum) {bit56.sum()}')
KC = k_phot(ORB_C)
print(f'  K of the centre of light of C from the positions (a0 {ORB_C["a0"]:.3f} mas, inclination {ORB_C["inc"]:.1f}°): {KC:.2f} ± '
      f'{KC * np.hypot(ORB_C["a0_err"] / ORB_C["a0"], ORB_C["plx_err"] / ORB_C["plx"]):.2f} km/s')
fC = fo_shape(tc, ORB_C)[:, 0]


def C_fit(mask=None, jmin=0.0, extra=None):
    m = np.ones(len(tc), bool) if mask is None else mask
    M = np.c_[np.ones(m.sum()), fC[m]]
    if extra is not None: M = np.c_[M, extra[m]]
    kind = np.zeros(m.sum(), int)
    K0, (lo, hi), j, d2 = profile_K(np.delete(M, 1, axis=1), M[:, 1], vc[m], ec[m], kind, (jmin, 0.0))
    s = np.sqrt(ec[m] ** 2 + j[0] ** 2); p, *_ = wls(M, vc[m], s)
    return K0, (lo, hi), j[0], d2, p[0]


print()
print('1. Prediction from the positions without fitting')
M0c = np.ones((len(tc), 1)); jc, _ = ml_jitter(M0c, vc, ec, np.zeros(len(tc), int))
sc_ = np.sqrt(ec ** 2 + jc[0] ** 2)
_, _, c2c0, _ = wls(M0c, vc, sc_)
for sgn in (+1, -1):
    _, _, c2s, _ = wls(M0c, vc - sgn * KC * fC, sc_)
    print(f'  sign {"+" if sgn > 0 else "-"}, K = {KC:.2f} without fitting: chi-square {c2s:.1f} against {c2c0:.1f} for a constant velocity (noise {jc[0]:.2f} km/s)')
K, (lo, hi), j, d2, g0 = C_fit()
print(f'  K free: {K:+.2f} km/s, 68 % [{lo:+.2f} .. {hi:+.2f}] (noise {j:.2f}), 2ΔlnL {d2:.1f}; ratio |K|/K_positions = {abs(K) / KC:.2f} '
      f'[{min(abs(lo), abs(hi)) / KC:.2f} .. {max(abs(lo), abs(hi)) / KC:.2f}]')

print()
print('2. False alarms: period search from the velocities of C alone')
SPAN_C = np.ptp(tc)
PSc = period_grid(30, 2500, SPAN_C, 5); TRc = trial_list(PSc, ntp=12)
scC = Scanner(M0c / sc_[:, None], lambda P, e, tp: rv_cols(tc, P, e, tp) / sc_[:, None], TRc)
gC, cbC = scC.gains(vc / sc_)
print(f'  grid of {len(PSc)} periods, {len(TRc)} trial orbits; best: ' + '; '.join(f'{P:.1f} d ({G:.1f})' for P, G in peaks_of(gC, TRc)))
pC, cC, _, _ = wls(np.c_[M0c, fC], vc, sc_)
resC = (vc - np.c_[M0c, fC] @ pC) / sc_
simC = sim_table(scC, M0c, sc_, resC, groups_by_gap(tc, 1.0), groups_by_gap(tc, 7.0), gC, cbC, 'C, whole search')
k477 = [k for k, tr in enumerate(TRc) if 440 < tr[0] < 520]
print(f'  gain in the window 440-520 d {gC[k477].max():.1f}; ')
# the 85 d peak after subtracting the 477 d orbit
scR = Scanner(np.c_[M0c, fC] / sc_[:, None], lambda P, e, tp: rv_cols(tc, P, e, tp) / sc_[:, None], TRc)
gR, cbR = scR.gains(vc / sc_)
k85 = [k for k, tr in enumerate(TRc) if 80 < tr[0] < 90]
print(f'  after subtracting the 477 d orbit: strongest residual periods ' + '; '.join(f'{P:.1f} ({G:.1f})' for P, G in peaks_of(gR, TRc, 3))
      + f'; in the window 80-90 d {gR[k85].max():.1f}')
simR = sim_table(scR, np.c_[M0c, fC], sc_, resC, groups_by_gap(tc, 1.0), groups_by_gap(tc, 7.0), gR, cbR, 'C, residual after 477 d')

print()
print('3. Stability of K of C (shape and phase from the positions)')
rowsK = [('all 43', None, 0.0), (f'without the {bit56.sum()} with bit 56', ~bit56, 0.0), ('noise at least 2 km/s', None, 2.0)]
eC = np.quantile(tc, np.linspace(0, 1, 7))
for b in range(6):
    rowsK.append((f'without block {b + 1} of 6 in time', ~((tc >= eC[b]) & (tc <= eC[b + 1])), 0.0))
Ks = []
for lab, m, jm in rowsK:
    K, (lo, hi), j, d2, g0 = C_fit(m, jm)
    Ks.append(abs(K))
    print(f'  {lab:28s}: K {K:+.2f} km/s [{lo:+.2f} .. {hi:+.2f}], noise {j:.2f}, 2ΔlnL {d2:.1f}, γ {g0:.2f}')
# leaving out one velocity at a time
jk = [abs(C_fit(np.arange(len(tc)) != i)[0]) for i in range(len(tc))]
print(f'  leaving out one velocity at a time: K from {min(jk):.2f} to {max(jk):.2f} km/s')

print()
print('4. Held-out measurements of C: K from 4/5, prediction of 1/5')
tot0, tot1, totP = [], [], []
for b in range(5):
    q = np.quantile(tc, [b / 5, (b + 1) / 5]); te = (tc >= q[0]) & (tc <= q[1]); tr = ~te
    M = np.c_[np.ones(len(tc)), fC]
    j, _ = ml_jitter(M[tr], vc[tr], ec[tr], np.zeros(tr.sum(), int)); s = np.sqrt(ec ** 2 + j[0] ** 2)
    p0, *_ = wls(M[tr, :1], vc[tr], s[tr]); p1, *_ = wls(M[tr], vc[tr], s[tr])
    r0 = vc[te] - M[te, :1] @ p0; r1 = vc[te] - M[te] @ p1
    # without fitting K: only the sign from the training part, K from the positions
    sg = np.sign(p1[1]); pz, *_ = wls(M[tr, :1], vc[tr] - sg * KC * fC[tr], s[tr]); rz = vc[te] - pz[0] - sg * KC * fC[te]
    tot0 += list(r0); tot1 += list(r1); totP += list(rz)
    print(f'  block {b + 1} (held out {te.sum()}): without the orbit {np.sqrt(np.mean(r0 ** 2)):.2f} km/s; K from the part {np.sqrt(np.mean(r1 ** 2)):.2f}; '
          f'K from the positions {np.sqrt(np.mean(rz ** 2)):.2f}')
print(f'  total: without the orbit {np.sqrt(np.mean(np.square(tot0))):.2f}; K from the part {np.sqrt(np.mean(np.square(tot1))):.2f}; '
      f'K from the positions {np.sqrt(np.mean(np.square(totP))):.2f} km/s')
