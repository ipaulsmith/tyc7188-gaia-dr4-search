"""Shared functions for the extra orbit checks of TYC 7188-1606-1.

Self-contained: no script outside this folder is imported.

Sources of the model:
 - position along the scan: Gaia DR4, CU3, section 4.5.1.2 (observation equations per transit)
   https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html
   w = sin(theta)*dRA* + cos(theta)*dDec + parallax_factor_al*plx
 - fields of the individual positions: Gaia DR4 datamodel, epoch_astrometry
   https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html
 - orbit in Thiele-Innes elements (A, B, F, G), X = cos E - e, Y = sqrt(1-e^2) sin E:
   dRA* = B X + G Y, dDec = A X + F Y (Gaia DR4, CU4 NSS, orbital models)
 - radial velocity: v = gamma + K [cos(nu+w) + e cos w]
"""
import csv, os, numpy as np
csv.field_size_limit(10 ** 8)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                         # orbits_extra/
BASE = os.path.dirname(ROOT)                         # root of the package
J2010_JD, J2017_5_JD = 2455197.5, 2457936.875

# Catalogue solutions of Gaia DR4 (nss_multiple_orbits, nss_two_body_orbit), rows taken from the Gaia archive on 2026-12-04
ORB_C = dict(P=477.30875471498297, e=0.21220822266161468, tp=217.90196842250472, w=57.66637796256846,
             a0=3.0354312539634623, a0_err=0.10180291, inc=74.74889269772973, inc_err=1.839207,
             plx=17.679585441051074, plx_err=0.09822956, P_err=1.5172883, e_err=0.053761583,
             ABFG=(0.488074054740456, 1.6889919509096338, -1.9364140166409474, -1.7351621042953067))
ORB_A_OUT = dict(P=504.8196399557011, e=0.4423660315638196, tp=-24.213839952987428, w=65.17411921891991,
                 a0=4.02427647036706, a0_err=0.046334196, inc=22.98825820086608, inc_err=1.8005979,
                 plx=17.667543250452137, plx_err=0.030802183)
ORB_A_IN = dict(P=17.44683064387075, e=0.3892842279014274, tp=2.9865259275315483, w=244.6815188353859,
                a0=0.3903783737086848, a0_err=0.043146852)
SB2_A = dict(P=17.434312623662514, e=0.2979359653586137, tp=0.32582972589982756, w=16.786697558212456,
             K1=18.34856955816976, K1e=0.793424, K2=20.464341225323007, K2e=0.8486769, g=14.406062348677821)
SRC = dict(A=5448465052078103040, B=5448465052078627584, C=5448465189517583360, D=5448465189517583232)


def arr(s):
    s = s.strip().strip('()')
    if not s: return np.array([])
    return np.array([float(x) if x.strip() not in ('NaN', 'null', '') else np.nan for x in s.split(',')])


def barr(s):
    return np.array([x.strip().lower() == 'true' for x in s.strip().strip('()').split(',')])


def load_ast(path, which='used'):
    """Individual Gaia DR4 positions -> one measurement per transit.
    Measurement of a transit: weighted mean over the CCDs AF1-AF9 (indices 1..9; 0 = SM is not used).
    which='used': only CCDs with used_by_agis_al; 'all': all CCDs with finite values.
    Error of a transit: max(formal error, scatter of the CCDs / sqrt(n))."""
    out = {k: [] for k in ('T', 'S', 'C', 'FW', 'W', 'E', 'MP', 'BL', 'NUSED', 'NCCD', 'TID', 'TPF', 'TAF', 'IPD', 'TH')}
    for r in csv.DictReader(open(path)):
        w, e = arr(r['centroid_pos_al']), arr(r['centroid_pos_error_al'])
        th, t = np.radians(arr(r['scan_pos_angle'])), arr(r['obs_time_tcb'])
        used = barr(r['used_by_agis_al'])
        ok = np.zeros(len(w), bool); ok[1:] = True
        ok &= np.isfinite(w) & np.isfinite(e) & (np.abs(w) < 1e4) & (e > 0)
        k = ok & used if which == 'used' else ok
        if k.sum() < 3: continue
        wt = 1 / e[k] ** 2
        tb = (np.nanmean(t[k]) + float(r['obs_time_bary_corr'])) / 1e9 / 86400 + J2010_JD
        out['W'].append((w[k] * wt).sum() / wt.sum())
        out['E'].append(max(np.sqrt(1 / wt.sum()), np.std(w[k], ddof=1) / np.sqrt(k.sum())))
        out['T'].append(tb - J2017_5_JD)                       # days from J2017.5, barycentric time
        ang = np.nanmean(th[k])
        out['S'].append(np.sin(ang)); out['C'].append(np.cos(ang)); out['TH'].append(np.degrees(ang))
        out['FW'].append(float(r['parallax_factor_al']))
        out['MP'].append(r['multipeak'].strip().lower() == 'true')
        out['BL'].append(r['blended'].strip().lower() == 'true')
        out['NUSED'].append(int(used[1:].sum())); out['NCCD'].append(int(ok.sum()))
        out['TID'].append(int(r['transit_id']))
        out['TPF'].append(r['transit_proc_flags']); out['TAF'].append(r['transit_acq_flags'])
        out['IPD'].append(r['ipd_error_al'])
    return {k: np.array(v) for k, v in out.items()}


def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def orbit_XY(t, P, e, tp):
    M = 2 * np.pi * (((t - tp) / P) % 1.0)
    E = kepler_E(M, e)
    return np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)


def orbit_cols(D, idx, P, e, tp):
    """4 orbit columns for the coefficients (A, B, F, G)."""
    X, Y = orbit_XY(D['T'][idx], P, e, tp)
    s, c = D['S'][idx], D['C'][idx]
    return np.c_[X * c, X * s, Y * c, Y * s]


def base_cols(D, idx, acc=True, harm=False, inner=None):
    t = D['T'][idx] / 365.25; s, c = D['S'][idx], D['C'][idx]
    cols = [s, c, t * s, t * c, D['FW'][idx]]
    if acc: cols += [0.5 * t * t * s, 0.5 * t * t * c]
    if harm:
        th = np.radians(D['TH'][idx]); cols += [np.cos(2 * th), np.sin(2 * th), np.cos(3 * th), np.sin(3 * th)]
    M = np.array(cols).T
    if inner is not None:
        M = np.c_[M, orbit_cols(D, idx, inner['P'], inner['e'], inner['tp'])]
    return M


def wls(M, y, sig):
    Mw, yw = M / sig[:, None], y / sig
    p, *_ = np.linalg.lstsq(Mw, yw, rcond=None)
    r = yw - Mw @ p
    cov = np.linalg.pinv(Mw.T @ Mw)
    return p, cov, float(r @ r), r


def a0_from_ABFG(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    return np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))


def inc_from_ABFG(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))
    return np.degrees(np.arccos(np.clip(v / a ** 2, -1, 1)))


def jitter_for(M, y, err, dof_extra=0):
    """Extra noise at which the reduced chi-square equals 1."""
    lo, hi = 0.0, 20.0
    n, k = M.shape
    for _ in range(60):
        j = (lo + hi) / 2
        _, _, c2, _ = wls(M, y, np.sqrt(err ** 2 + j ** 2))
        if c2 / (n - k - dof_extra) > 1: lo = j
        else: hi = j
    return (lo + hi) / 2


def period_grid(pmin, pmax, span_days, oversample=5):
    f = np.arange(1 / pmax, 1 / pmin, 1 / (span_days * oversample))
    return np.sort(1 / f)


def trial_list(Ps, es=(0.0, 0.2, 0.4, 0.6), ntp=16):
    out = []
    for P in Ps:
        for e in es:
            if e == 0: out.append((P, 0.0, 0.0)); continue
            for tp in np.linspace(0, P, ntp, endpoint=False):
                out.append((P, e, tp))
    return out


class Scanner:
    """Fast scan over trial orbits: the orbit columns are projected once, after removing the base model,
    then the chi-square gain for any data is one matrix multiplication.
    Gain = |Q^T y|^2, where Q is an orthonormal basis of the projected orbit columns."""
    def __init__(self, base_w, col_fn, trials):
        self.trials = trials
        Qb, _ = np.linalg.qr(base_w)
        self.Qb = Qb
        N = base_w.shape[0]
        Qs = []
        for tr in trials:
            O = col_fn(*tr)
            O = O - Qb @ (Qb.T @ O)
            q, rr = np.linalg.qr(O)
            good = np.abs(np.diag(rr)) > 1e-9 * max(1, np.abs(rr).max())
            q = q[:, good]
            if q.shape[1] < O.shape[1]: q = np.c_[q, np.zeros((N, O.shape[1] - q.shape[1]))]
            Qs.append(q.T)
        self.Q = np.concatenate(Qs, 0)          # (T*k, N)
        self.k = O.shape[1]

    def gains(self, yw):
        """yw: (N,) or (N, S) weighted data. Returns the gain (T,) or (T, S) and the chi-square of the base model."""
        one = yw.ndim == 1
        Y = yw[:, None] if one else yw
        Yr = Y - self.Qb @ (self.Qb.T @ Y)
        c2b = (Yr ** 2).sum(0)
        Z = self.Q @ Yr
        g = (Z.reshape(len(self.trials), self.k, -1) ** 2).sum(1)
        return (g[:, 0], c2b[0]) if one else (g, c2b)


def groups_by_gap(t, gap):
    o = np.argsort(t); g = np.zeros(len(t), int); cur = 0
    for a, b in zip(o[:-1], o[1:]):
        if t[b] - t[a] > gap: cur += 1
        g[b] = cur
    return g


def nu_of(t, P, e, tp):
    M = 2 * np.pi * (((t - tp) / P) % 1.0)
    E = kepler_E(M, e)
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


def rv_f(t, P, e, tp, w):
    nu = nu_of(t, P, e, tp); wr = np.radians(w)
    return np.cos(nu + wr) + e * np.cos(wr)


def rv_cols(t, P, e, tp):
    """K*[cos(nu+w)+e cos w] = (K cos w)(cos nu + e) + (K sin w)(-sin nu): two linear columns."""
    nu = nu_of(t, P, e, tp)
    return np.c_[np.cos(nu) + e, -np.sin(nu)]


def load_rv_C():
    rows = [r for r in csv.DictReader(open(os.path.join(BASE, 'check2/data/rvs_C.csv'))) if r['rv_validity_flag'] == 'true']
    t = np.array([float(r['obs_time_rv']) for r in rows]) + J2010_JD - J2017_5_JD
    v = np.array([float(r['radial_velocity']) for r in rows]); e = np.array([float(r['radial_velocity_error']) for r in rows])
    return t, v, e, rows


def load_rv_A():
    D = [r for r in csv.DictReader(open(os.path.join(BASE, 'check3/data/rvs_A_double.csv')))
         if r['rv_validity_flag_primary'] == 'true' and r['rv_validity_flag_secondary'] == 'true']
    S = [r for r in csv.DictReader(open(os.path.join(BASE, 'check3/data/rvs_A_single.csv'))) if r['rv_validity_flag'] == 'true']
    g = lambda rr, k: np.array([float(r[k]) for r in rr])
    td = g(D, 'obs_time_rv') + J2010_JD - J2017_5_JD; ts = g(S, 'obs_time_rv') + J2010_JD - J2017_5_JD
    out = dict(td=td, va=g(D, 'radial_velocity_primary'), ea=g(D, 'radial_velocity_primary_error'),
               vb=g(D, 'radial_velocity_secondary'), eb=g(D, 'radial_velocity_secondary_error'),
               vsd=g(D, 'radial_velocity_single'), esd=g(D, 'radial_velocity_single_error'),
               okd=np.array([r['rv_single_validity_flag'] == 'true' for r in D]),
               reord=np.array([r['is_reordered'] == 'true' for r in D]),
               ts=ts, vs=g(S, 'radial_velocity'), es=g(S, 'radial_velocity_error'))
    return out


def sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
