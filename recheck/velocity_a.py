"""Independent fit of the Gaia DR4 radial velocities of star A: is the 505 d orbit in them?

Question: do the velocities of the close pair Aa1 and Aa2 show the outer 505 d orbit of A,
and how much do its amplitude and phase depend on how the velocities are selected and
weighted?

Inputs: ../check3/data/rvs_A_double.csv (23 transits with two sets of lines) and
../check3/data/rvs_A_single.csv (11 transits with one blended line). The Gaia orbits of A
are written below. groups and EPOCH come from astrometry.py.

Steps:
 1. Model: mean velocity, the inner 17.4 d orbit for each line, an amplitude for the
    blended line, the outer orbit with the catalogue shape. Fit the amplitude K of the
    outer orbit and the extra noise (fit_model).
 2. Four variants, each with and without the outer orbit: grid-geometry, fixed-inner,
    free-inner, correlated pairs.
 3. Let the time of periastron of the outer orbit go free; intervals of K.
 4. Separate amplitudes for the blended-line and the two-line velocities.
 5. K from simpler selections: midpoints of the two lines, the 11 blended lines, the 23
    two-line transits extracted as a single star, all 34 with one template.
 6. window(): sinusoid scan of 3000 periods from 40 to 2500 d; the same scan of a noiseless
    505 d orbit on the same dates; 5000 noise sets of each of three kinds.
 7. Fit with separate zero points for the two kinds of velocities.

Outputs: the printed report (saved as velocity_a_out.txt).
Run: cd recheck && python velocity_a.py > velocity_a_out.txt
"""

import csv
from pathlib import Path
import numpy as np
from scipy import optimize, signal
from astrometry import groups, EPOCH

BASE = Path(__file__).resolve().parents[1]
IN0 = np.array([17.43431262, 0.29793597, 16.7866976, 0.32582973])
AUTHOR = np.array([17.44631262, 0.26793597, 12.7866976, 0.32582973])
OUT = np.array([504.81963996, 0.44236603, 65.17411922, -24.21383995])


def shape(t, params):
    p, e, w, tp = params
    w = np.deg2rad(w)
    m = (t - tp) * (2 * np.pi / p)
    E = m.copy()
    for _ in range(7):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return (
        (1 - e * e) * np.cos(w) * np.cos(E) - np.sqrt(1 - e * e) * np.sin(w) * np.sin(E)
    ) / (1 - e * np.cos(E))


def column(rows, key):
    return np.array([float(r[key]) for r in rows])


double = [
    r
    for r in csv.DictReader((BASE / "check3/data/rvs_A_double.csv").open())
    if r["rv_validity_flag_primary"] == r["rv_validity_flag_secondary"] == "true"
]
single = [
    r
    for r in csv.DictReader((BASE / "check3/data/rvs_A_single.csv").open())
    if r["rv_validity_flag"] == "true"
]
nd = len(double)
ns = len(single)
td = column(double, "obs_time_rv") - EPOCH
ts = column(single, "obs_time_rv") - EPOCH
va, ea, vb, eb = [
    column(double, "radial_velocity_" + k)
    for k in ("primary", "primary_error", "secondary", "secondary_error")
]
cab = column(double, "covariance_v1_v2")
vs = column(single, "radial_velocity")
es = column(single, "radial_velocity_error")
flip = np.array([r["is_reordered"] == "false" for r in double])
T = np.r_[td, td, ts]
Y = np.r_[va, vb, vs]
errors = np.r_[ea, eb, es]
inner_bounds = [(-3, 3), (0.06, 0.68), (-100, 100), (-5, 5)]


def matrix(inn, ext=None, labels=flip):
    fd = shape(td, inn)
    fs = shape(ts, inn)
    z = np.zeros(ns)
    col = [
        np.ones(len(T)),
        np.r_[fd * (~labels), fd * labels, z],
        np.r_[-fd * labels, -fd * (~labels), z],
        np.r_[np.zeros(2 * nd), fs],
    ]
    if ext is not None:
        col.append(shape(T, ext))
    return np.column_stack(col)


def whiten(arr, jd, js, common, cov=True):
    # Cholesky of each 2x2 covariance, with optional common shift of both components.
    s1 = np.sqrt(ea**2 + jd**2 + common**2)
    off = ((cab if cov else 0) + common**2) / s1
    s2 = np.sqrt(eb**2 + jd**2 + common**2 - off**2)
    ss = np.hypot(es, js)
    sd = np.r_[s1, s2, ss]
    out = arr / sd[:, None]
    out[nd : 2 * nd] -= (off / s2)[:, None] * out[:nd]
    return out, np.log(sd).sum()


def fit_model(
    inn=AUTHOR,
    outer=OUT,
    free_inner=False,
    common=False,
    fix_k=None,
    free_phase=False,
    keep_cov=True,
    start=None,
    js_floor=0.0,
    split_k=False,
    separate_zero=False,
):
    slots = [3.0, max(0.5, js_floor) ** 2]
    bounds = [(0.01, 15.0), (js_floor**2, 225.0)]
    if common:
        slots += [2.5]
        bounds += [(0.001, 15.0)]
    if free_inner:
        slots += list(np.r_[(inn[0] - 17.44) * 100, inn[1:]])
        bounds += inner_bounds
    if free_phase:
        slots += [outer[3]]
        bounds += [(-530, 530)]

    def evaluate(x, ret=False):
        n = 3 if common else 2
        ip = inn
        if free_inner:
            ip = np.r_[17.44 + x[n] / 100, x[n + 1 : n + 4]]
        op = None if outer is None else outer.copy()
        if free_phase:
            op[3] = x[-1]
        X = matrix(ip, op)
        y = Y
        if separate_zero:
            X = np.insert(X, 1, np.r_[np.zeros(2 * nd), np.ones(ns)], axis=1)
        if split_k:
            X = np.column_stack((X, X[:, -1] * np.r_[np.ones(2 * nd), np.zeros(ns)]))
        if fix_k is not None:
            y = y - X[:, -1] * fix_k
            X = X[:, :-1]
        W, det = whiten(
            np.column_stack((X, y)),
            x[0],
            np.sqrt(x[1]),
            x[2] if common else 0.0,
            keep_cov,
        )
        M = W[:, :-1]
        b = np.linalg.lstsq(M, W[:, -1], rcond=None)[0]
        r = W[:, -1] - M @ b
        score = 0.5 * (r @ r) + det
        if ret:
            physical = x.copy()
            physical[1] = np.sqrt(x[1])
            return score, b, np.sqrt(np.diag(np.linalg.inv(M.T @ M))), physical, ip, op
        return score

    x = np.array(slots) if start is None else start.copy()
    if start is not None:
        x[1] = x[1] ** 2
    opt = optimize.minimize(
        evaluate,
        x,
        method="L-BFGS-B",
        bounds=bounds,
        options={"ftol": 1e-12, "gtol": 3e-7, "maxiter": 600},
    )
    return evaluate(opt.x, True)


def singlefit(y, X, err):
    def calc(j, ret=False):
        s = np.hypot(err, j)
        W = X / s[:, None]
        b = np.linalg.lstsq(W, y / s, rcond=None)[0]
        r = (y - X @ b) / s
        nll = r @ r / 2 + np.log(s).sum()
        return (b, np.sqrt(np.diag(np.linalg.inv(W.T @ W))), nll, j) if ret else nll

    j = optimize.minimize_scalar(calc, bounds=(0, 30), method="bounded").x
    return calc(j, True)


def local_peaks(P, pow, k=7):
    loc = signal.find_peaks(pow)[0]
    top = loc[np.argsort(pow[loc])[::-1][:k]]
    return np.round(np.c_[P[top], pow[top]], 2)


def window():
    # A conditional replication of the period search at fixed inner orbit, labels and noise.
    X = matrix(AUTHOR)
    s = np.sqrt(errors**2 + np.r_[np.full(2 * nd, 3.25**2), np.full(ns, 1.0)])
    Q = np.linalg.qr(X / s[:, None])[0]
    Yw = Y / s
    R = Yw - Q @ (Q.T @ Yw)
    P = np.geomspace(40, 2500, 3000)
    arg = 2 * np.pi * T[None, :] / P[:, None]
    trig = np.stack((np.cos(arg) / s, np.sin(arg) / s), axis=-1)
    trig -= Q @ (Q.T @ trig)
    proj = np.linalg.qr(trig)[0].transpose(0, 2, 1).reshape(-1, len(T))

    def power(y):
        return np.sum((proj @ y).reshape(len(P), 2, -1) ** 2, axis=1)

    actual = power(R)[:, 0]
    target = OUT[0]
    a = 2 * np.pi * T / target
    z = np.c_[np.cos(a), np.sin(a)] / s[:, None]
    z -= Q @ (Q.T @ z)
    ref = np.linalg.norm(np.linalg.qr(z)[0].T @ R) ** 2
    print(
        "period scan",
        P[np.argmax(actual)],
        actual.max(),
        "at Gaia",
        ref,
        "count",
        sum(actual >= ref),
        "local maxima",
        local_peaks(P, actual),
    )
    clean = power(-3.3 * shape(T, OUT) / s)[:, 0]
    print(
        "injected noiseless eccentric outer with true sampling, local maxima and fractions of strongest",
        local_peaks(P, clean / clean.max()),
    )
    print(
        "Kep injection power at 53,46",
        [(p, clean[np.argmin(abs(P - p))] / clean.max()) for p in (53, 46)],
    )
    rng = np.random.default_rng(5505)
    B = 5000
    for kind in ("white", "visit-1", "visit-7"):
        g = groups(T, 1.0 if kind == "visit-1" else 7.0)
        sims = (
            rng.normal(size=(len(T), B))
            if kind == "white"
            else R[:, None] * rng.choice([-1, 1], (g.max() + 1, B))[g]
        )
        peaks = np.concatenate(
            [power(b).max(axis=0) for b in np.array_split(sims, 25, axis=1)]
        )
        print(
            "period null",
            kind,
            "groups",
            len(T) if kind == "white" else g.max() + 1,
            "exceedences",
            np.sum(peaks >= actual.max()),
            "/",
            B,
            "95/99/max",
            np.percentile(peaks, [95, 99, 100]),
        )


def main():
    datafit = {}
    for tag, kw in [
        ("grid-geometry", dict(keep_cov=False, js_floor=0.2)),
        ("fixed-inner", {}),
        ("free-inner", dict(free_inner=True)),
        ("correlated pairs", dict(free_inner=True, common=True)),
    ]:
        a = fit_model(**kw)
        b = fit_model(outer=None, **kw)
        datafit[tag] = a
        print(
            tag,
            "gamma,K,error; 2dlogL; jit and inner; null fits",
            a[1][[0, -1]],
            a[2][[0, -1]],
            2 * (b[0] - a[0]),
            a[3],
            a[4],
            b[1],
            b[3],
            b[4],
            flush=True,
        )
    for common, tag in [(False, "free-inner"), (True, "correlated pairs")]:
        a = datafit[tag]
        kw = dict(common=common, free_inner=True)
        phases = []
        for tp in [-200.0, -50.0, 22.0, 125.0, 220.0]:
            o = OUT.copy()
            o[3] = tp
            phases.append(fit_model(outer=o, free_phase=True, **kw))
        b = min(phases, key=lambda z: z[0])
        print(
            tag,
            "periastron profiled best tp K, 2delta",
            b[5][3],
            b[1][-1],
            2 * (a[0] - b[0]),
        )

        def delta(k):
            return 2 * (fit_model(fix_k=k, start=a[3], **kw)[0] - a[0])

        khat = a[1][-1]
        for level in (1.0, 3.84):
            print(
                "profile K interval",
                tag,
                level,
                [
                    optimize.brentq(lambda k: delta(k) - level, *interval)
                    for interval in [(-9.0, khat), (khat, -0.3)]
                ],
            )
    for common, tag in [(False, "free-inner"), (True, "correlated pairs")]:
        split = fit_model(free_inner=True, common=common, split_k=True)
        print(
            "separate amplitudes",
            tag,
            "mixed,double, improvement 2dlogL",
            split[1][-2],
            sum(split[1][-2:]),
            2 * (datafit[tag][0] - split[0]),
        )
    fd = shape(td, IN0)
    outer = shape(td, OUT)
    midpoint = (va + vb) / 2
    se = np.sqrt((ea**2 + eb**2 + 2 * cab) / 4)
    for name, y, X, err in [
        ("centres independent of labels", midpoint, np.c_[np.ones(nd), outer], se),
        ("centres with inner term", midpoint, np.c_[np.ones(nd), fd, outer], se),
    ]:
        a = singlefit(y, X, err)
        b = singlefit(y, X[:, :-1], err)
        print(name, a[:2], "jitter", a[3], "2delta", 2 * (b[2] - a[2]))
    alt = column(double, "radial_velocity_single")
    alt_err = column(double, "radial_velocity_single_error")
    assert all(r["rv_single_validity_flag"] == "true" for r in double)
    for name, t, y, err in [
        ("11 mixed", ts, vs, es),
        ("23 same transits extracted as single", td, alt, alt_err),
        ("34 one-template", np.r_[td, ts], np.r_[alt, vs], np.r_[alt_err, es]),
    ]:
        X = np.c_[np.ones(len(t)), shape(t, AUTHOR), shape(t, OUT)]
        a = singlefit(y, X, err)
        b = singlefit(y, X[:, :-1], err)
        print(name, a[:2], "jitter", a[3], "2delta", 2 * (b[2] - a[2]))
    window()
    # Allow the single-line and double-line extractions to have different zero points.
    fits = [
        fit_model(outer=o, common=True, free_inner=True, separate_zero=True)
        for o in (None, OUT)
    ]
    print(
        "separate zero points for mixed/pairs, correlated pair noise: mixed offset, K, 2dlogL",
        fits[1][1][1],
        fits[1][1][-1],
        2 * (fits[0][0] - fits[1][0]),
    )


if __name__ == "__main__":
    main()
