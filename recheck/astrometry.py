"""Independent re-fit of the orbits of C and A from the single-transit positions of Gaia DR4.

Question: does a second, separately written reduction of the same transits give the same
orbits of C (477 d) and A (505 d), and does star D or noise imitate the orbit of C?

Inputs: ../check2/data/ast_C.csv, ast_D.csv, ast_A.csv (Gaia DR4 epoch astrometry) and
../check2/periodogram_C.txt (written by check2/check2_epoch_fit.py). The catalogue orbits
and the extra noise per transit are written below.

Steps:
 1. Read the transits: one weighted mean per transit over the CCDs AF1-AF9 that Gaia used.
    Count the transits used and the transits Gaia did not use, for C, D and A.
 2. C: fit the catalogue orbit shape, then fit period, eccentricity and time of periastron
    freely, then hold the period at 477.31 d and at 504.82 d.
 3. C: free fit with scan-angle terms (harmonics 2 and 3), free fits on the two halves in
    time, and the five deepest minima of the check2 periodogram.
 4. A: the same as step 2, with the inner 17.4 d orbit kept in the model.
 5. Compare the transit times of C and A.
 6. D: fit the size of the wobble of C, taken as a fixed template, to the transits of D.
 7. Sign-flip test for C: residual signs flipped by groups of transits (gaps of 1 d and of
    7 d), 499 sets each, every set searched on the same grid of trial orbits as the data.

Outputs: the printed report (saved as astrometry_out.txt). The other scripts of this folder
import read, base, orbit, ls, groups and the constants from this file.
Run: cd recheck && python astrometry.py > astrometry_out.txt
"""

import csv
from pathlib import Path
import numpy as np
from scipy import optimize, signal, stats

BASE = Path(__file__).resolve().parents[1]
EPOCH = 2739.375  # J2017.5 as BJD(TCB) minus 2455197.5
C_ORB = (477.3087547, 0.21220822, 217.90197)
A_OUT = (504.8196400, 0.44236603, -24.21384)
A_IN = (17.44683064, 0.38928423, 2.986526)


def read(name, selected=True):
    out = []
    for r in csv.DictReader((BASE / "check2" / "data" / f"ast_{name}.csv").open()):

        def arr(k):
            return np.array(
                [
                    float(x) if x.strip() not in ("", "null") else np.nan
                    for x in r[k].strip("()").split(",")
                ]
            )[1:]

        flag = np.array(
            [x.strip() == "true" for x in r["used_by_agis_al"].strip("()").split(",")]
        )[1:]
        y, err, th, t = [
            arr(k)
            for k in (
                "centroid_pos_al",
                "centroid_pos_error_al",
                "scan_pos_angle",
                "obs_time_tcb",
            )
        ]
        choose = np.isfinite(y + err + th + t) & (err > 0) & (abs(y) < 1e4)
        if selected:
            choose &= flag
        if choose.sum() < 3:
            continue
        y, err, th, t = [v[choose] for v in (y, err, th, t)]
        w = err**-2
        sine, cosine = [
            np.average(fn(np.deg2rad(th)), weights=w) for fn in (np.sin, np.cos)
        ]
        time = (
            np.average(t, weights=w) + float(r["obs_time_bary_corr"])
        ) / 8.64e13 - EPOCH
        out.append(
            (
                time,
                sine,
                cosine,
                float(r["parallax_factor_al"]),
                np.average(y, weights=w),
                max(w.sum() ** -0.5, y.std(ddof=1) / np.sqrt(y.size)),
                int(r["transit_id"]),
                r["multipeak"] == "true",
                r["blended"] == "true",
                flag.any(),
            )
        )
    return np.array(
        out,
        dtype=[
            ("t", "f8"),
            ("s", "f8"),
            ("c", "f8"),
            ("pf", "f8"),
            ("y", "f8"),
            ("err", "f8"),
            ("tid", "i8"),
            ("mp", "?"),
            ("blend", "?"),
            ("used", "?"),
        ],
    )


def xy(t, P, e, tp):
    m = np.remainder((t - tp) * (2 * np.pi / P) + np.pi, 2 * np.pi) - np.pi
    E = m + 0.85 * e * np.sign(np.sin(m))
    for _ in range(9):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    return np.cos(E) - e, np.sin(E) * np.sqrt(1 - e * e)


def orbit(d, params):
    x, y = xy(d["t"], *params)
    return np.column_stack((d["c"] * x, d["s"] * x, d["c"] * y, d["s"] * y))


def base(d, acc=True, harmonics=()):
    t, s, c = d["t"] / 365.25, d["s"], d["c"]
    th = np.arctan2(s, c)
    cols = [s, c, s * t, c * t, d["pf"]]
    if acc:
        cols.extend((s * t * t / 2, c * t * t / 2))
    for m in harmonics:
        cols.extend((np.cos(m * th), np.sin(m * th)))
    return np.column_stack(cols)


def ls(M, y, sigma):
    W = M / sigma[:, None]
    b = np.linalg.lstsq(W, y / sigma, rcond=None)[0]
    r = (y - M @ b) / sigma
    return b, np.linalg.inv(W.T @ W), r @ r


def fit_orbit(d, M, sig, seed, fixed=False):
    def evaluate(values):
        orb = (seed[0], *values) if fixed else values
        if not (0 <= orb[1] < 0.9 and orb[0] > 0):
            return 1e15
        return ls(np.column_stack((M, orbit(d, orb))), d["y"], sig)[2]

    initial = np.asarray(seed[1:] if fixed else seed)
    # scipy chooses a very small simplex when an element starts at zero
    step = np.asarray([0.04, 18.0] if fixed else [1.0, 0.04, 18.0])
    best = optimize.minimize(
        evaluate,
        initial,
        method="Nelder-Mead",
        options={
            "initial_simplex": np.vstack((initial, initial + np.diag(step))),
            "xatol": 1e-7,
            "fatol": 1e-8,
        },
    )
    p = (seed[0], *best.x) if fixed else best.x
    return np.array(p), best.fun


def groups(t, gap):
    order = np.argsort(t)
    ids = np.empty(len(t), int)
    ids[order] = np.r_[0, np.cumsum(np.diff(t[order]) > gap)]
    return ids


def blocks_on_grid(d, M, sigma, trials=499):
    """Use exactly the same bank for data and every null, double projection against background."""
    rng = np.random.default_rng(7188)
    q = np.linalg.qr(M / sigma[:, None])[0]
    obs = d["y"] / sigma
    resid = obs - q @ (q.T @ obs)
    cols = [resid[:, None]]
    groupsizes = []
    for gap in (1.0, 7.0):
        g = groups(d["t"], gap)
        groupsizes.append(int(g.max() + 1))
        signs = rng.choice([-1, 1], (g.max() + 1, trials))
        cols.append(resid[:, None] * signs[g])
    Y = np.column_stack(cols)
    peaks = np.zeros(Y.shape[1])
    periods = np.exp(np.linspace(np.log(60), np.log(2500), 260))
    for P in periods:
        X = np.array(
            [
                orbit(d, (P, e, tp)) / sigma[:, None]
                for e in (0.0, 0.2, 0.4, 0.6)
                for tp in (np.linspace(0, P, 24, endpoint=False) if e else [0.0])
            ]
        )
        X -= q @ (q.T @ X)
        u = np.linalg.qr(X)[0].transpose(0, 2, 1).reshape(-1, len(d))
        powers = (u @ Y).reshape(-1, 4, Y.shape[1])
        peaks = np.maximum(peaks, np.max(np.sum(powers**2, axis=1), axis=0))
    print("same-grid observed", peaks[0])
    for n, v in zip(groupsizes, np.split(peaks[1:], 2)):
        print(
            "wild residual sign by visit groups",
            n,
            "reps",
            len(v),
            "exceed",
            sum(v >= peaks[0] - 1e-6),
            "q95 q99 max",
            np.percentile(v, [95, 99, 100]),
        )


def main():
    C, D, A = map(read, ("C", "D", "A"))
    for name, d in zip("CDA", (C, D, A)):
        full = read(name, False)
        h = full[~full["used"]]
        print(
            name,
            "used",
            len(d),
            "MP",
            d["mp"].sum(),
            "blend",
            d["blend"].sum(),
            "held",
            len(h),
            "held blend/MP",
            h["blend"].sum(),
            h["mp"].sum(),
        )
    for name, d, params, jitter, inner in [
        ("C", C, C_ORB, 0.314, ()),
        ("A", A, A_OUT, 0.079, (A_IN,)),
    ]:
        M = base(d, acc=name == "C")
        sig = np.hypot(d["err"], jitter)
        for orb in inner:
            M = np.column_stack((M, orbit(d, orb)))
        fit, cov, chi = ls(np.column_stack((M, orbit(d, params))), d["y"], sig)
        print(
            name,
            "plx",
            fit[4],
            "TI",
            fit[-4:],
            "a0",
            np.linalg.svd(fit[-4:].reshape(2, 2), compute_uv=False)[0],
            "chi",
            chi,
            "free P,e,tp and chi",
            fit_orbit(d, M, sig, params),
        )
        for P in (C_ORB[0], A_OUT[0]):
            seeds = [(P, e, t) for e in (0.2, 0.44) for t in np.arange(0, P, P / 4)]
            best = min(
                (fit_orbit(d, M, sig, seed, True) for seed in seeds), key=lambda r: r[1]
            )
            print(name, "exact P", P, best)
        if name == "C":
            for k in (3,):
                H = base(d, harmonics=(2, k))
                print("with angle harmonics", fit_orbit(d, H, sig, params))
            for subset in np.split(d[np.argsort(d["t"])], [len(d) // 2]):
                print(
                    "half",
                    len(subset),
                    fit_orbit(
                        subset, base(subset), np.hypot(subset["err"], jitter), params
                    ),
                )
            periodogram = np.loadtxt(BASE / "check2" / "periodogram_C.txt")
            local = periodogram[signal.find_peaks(-periodogram[:, 1])[0]]
            print(
                "other local minima of original grid",
                local[np.argsort(local[:, 1])[:5]],
            )
    distance = abs(C["t"][:, None] - A["t"])
    near = distance.argmin(axis=1)
    dt = distance[np.arange(len(C)), near] * 86400
    fov = lambda k: 1 + ((k >> 15) & 3)
    row = lambda k: (k >> 12) & 7
    print(
        "C vs A: within 5/10/60 sec",
        [(dt < v).sum() for v in (5, 10, 60)],
        "FoV matches/row matches at <60s",
        np.sum((dt < 60) & (fov(C["tid"]) == fov(A["tid"][near]))),
        np.sum((dt < 60) & (row(C["tid"]) == row(A["tid"][near]))),
        "seconds quantiles where matched",
        np.percentile(dt[dt < 60], [0, 50, 100]),
        "delta angle max deg",
        np.max(
            np.degrees(
                np.arccos(np.clip(C["c"] * A["c"][near] + C["s"] * A["s"][near], -1, 1))
            )[dt < 60]
        ),
    )
    sc = np.hypot(C["err"], 0.314)
    sd = np.hypot(D["err"], 1.44)
    M = base(C)
    MC = np.column_stack((M, orbit(C, C_ORB)))
    bc, _, _ = ls(MC, C["y"], sc)
    template = orbit(D, C_ORB) @ bc[-4:]
    MD = base(D)
    N = np.column_stack((MD, template))
    bd, cv, c2 = ls(N, D["y"], sd)
    c0 = ls(MD, D["y"], sd)[2]
    cf = ls(np.column_stack((MD, orbit(D, C_ORB))), D["y"], sd)[2]
    g = groups(D["t"], 7)
    resid = (D["y"] - N @ bd) / sd
    score = (N / sd[:, None]) * resid[:, None]
    scoregroup = np.array([score[g == i].sum(0) for i in np.unique(g)])
    blockerr = np.sqrt(
        (cv @ (scoregroup.T @ scoregroup) @ cv)[-1, -1]
        * len(np.unique(g))
        / (len(np.unique(g)) - 1)
        * (len(D) - 1)
        / (len(D) - len(bd))
    )
    print(
        "D signed response to C +/- formal / block SE",
        bd[-1],
        cv[-1, -1] ** 0.5,
        blockerr,
        "delta full D orbit",
        c0 - cf,
        "chi4 tail",
        stats.chi2.sf(c0 - cf, 4),
        "flux ratio",
        10 ** (0.4 * (15.55 - 13.19)),
    )
    blocks_on_grid(C, M, sc)


if __name__ == "__main__":
    main()
