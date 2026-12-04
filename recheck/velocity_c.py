"""Independent fit of the Gaia DR4 radial velocities of star C with the 477 d orbit shape.

Question: do the velocities of C follow the 477 d orbit when its period, shape and phase
are taken from the Gaia catalogue and only the amplitude and the mean velocity are fitted?

Inputs: ../check2/data/rvs_C.csv (43 valid velocities), nss_multiple_orbits.csv (orbit of
C, its errors and correlations) and ../check2/data/ast_C.csv (scan angles). Functions come
from astrometry.py and velocity_a.py.

Steps:
 1. Plain means of the velocities.
 2. Fit mean velocity, amplitude K and extra noise with the orbit shape held.
 3. The same fit at three set values of the extra noise: 0, the fitted value, 2.64 km/s.
 4. Add scan-angle terms (harmonics 1 and 2) for the velocities matched to a transit.
 5. Leave out the velocities with bit 56 of radial_velocity_status; two halves in time.
 6. Sinusoid scan of 6000 periods from 20 to 2000 d: data, residuals, model.
 7. Sign-flip test of the strongest residual peak, 2000 sets, two ways of grouping.
 8. Sign-flip test of the 477 d orbit itself: 20000 sets, signs flipped by groups of
    velocities taken within a day.
 9. Correlations of the orbit values from the catalogue; predicted velocity at the date of
    the GALAH spectrum of 2014, without and with these correlations.

Outputs: the printed report (saved as velocity_c_out.txt).
Run: cd recheck && python velocity_c.py > velocity_c_out.txt
"""

import csv
import numpy as np
from astrometry import BASE, EPOCH, groups
from velocity_a import shape, column, singlefit


def linear(X, y, s):
    W = X / s[:, None]
    b = np.linalg.lstsq(W, y / s, rcond=None)[0]
    r = (y - X @ b) / s
    return b, np.linalg.inv(W.T @ W), float(r @ r)


def spectra(t, s, base, P):
    q = np.linalg.qr(base / s[:, None])[0]
    th = 2 * np.pi * t[None, :] / P[:, None]
    Z = np.stack((np.cos(th) / s, np.sin(th) / s), axis=-1)
    Z -= q @ (q.T @ Z)
    Q = np.linalg.qr(Z)[0].transpose(0, 2, 1).reshape(-1, len(t))
    return lambda v: np.sum((Q @ v).reshape(len(P), 2, -1) ** 2, axis=1)


def main():
    data = [
        r
        for r in csv.DictReader((BASE / "check2/data/rvs_C.csv").open())
        if r["rv_validity_flag"] == "true"
    ]
    t = column(data, "obs_time_rv") - EPOCH
    y = column(data, "radial_velocity")
    s = column(data, "radial_velocity_error")
    row = [
        r
        for r in csv.DictReader((BASE / "recheck/nss_multiple_orbits.csv").open())
        if r["source_id"] == "5448465189517583360"
    ][0]
    keys = ["period", "eccentricity", "arg_periastron", "t_periastron"]
    par = np.array([float(row[k]) for k in keys])
    f = shape(t, par)
    U = np.ones((len(t), 1))
    X = np.c_[U, f]
    print(
        "ordinary weighted mean, unweighted mean, median",
        np.average(y, weights=s**-2),
        np.mean(y),
        np.median(y),
    )
    fit = singlefit(y, X, s)
    null = singlefit(y, U, s)
    print(
        "profile jitter fitted gamma K; conditional errors; 2dlogL; jitters",
        fit[0],
        fit[1],
        2 * (null[2] - fit[2]),
        fit[3],
        null[3],
    )
    j = fit[3]
    for jitter in (0.0, j, 2.64):
        sd = np.hypot(s, jitter)
        b, c, c2 = linear(X, y, sd)
        print(
            "jitter",
            jitter,
            "gamma,K,sigma chi2,dchi",
            b,
            np.sqrt(np.diag(c)),
            c2,
            linear(U, y, sd)[2] - c2,
        )
    angles = {
        r["transit_id"]: np.nanmean(
            np.fromstring(r["scan_pos_angle"].strip("()"), sep=",")
        )
        for r in csv.DictReader((BASE / "check2/data/ast_C.csv").open())
    }
    th = np.array([angles.get(r["transit_id"], np.nan) for r in data]) * np.pi / 180
    k = np.isfinite(th)
    h = th[k]
    H = np.c_[U[k], np.sin(h), np.cos(h), np.sin(2 * h), np.cos(2 * h)]
    a = singlefit(y[k], np.c_[H, f[k]], s[k])
    b = singlefit(y[k], H, s[k])
    print(
        "angle matched n, K+ harmonics 1&2, conditional SE, profiled dlogL*2",
        k.sum(),
        a[0][-1],
        a[1][-1],
        2 * (b[2] - a[2]),
    )
    debl = np.array([bool((int(r["radial_velocity_status"]) >> 56) & 1) for r in data])
    for name, k in [
        ("exclude bit56", ~debl),
        ("two clock halves 1", t < np.median(t)),
        ("two clock halves 2", t >= np.median(t)),
    ]:
        a = singlefit(y[k], X[k], s[k])
        print(name, k.sum(), a[0], a[1], a[3])
    P = np.linspace(20, 2000, 6000)
    i85 = np.argmin(abs(P - 85.4))
    z0 = spectra(t, s, U, P)
    z1 = spectra(t, s, X, P)
    v = linear(X, y, s)[0]
    pred = X @ v
    r = y - pred
    pw = z0(y / s)[:, 0]
    post = z0(r / s)[:, 0]
    model = z0(pred / s)[:, 0]
    p85 = z1(y / s)[:, 0]
    mx = np.argmax(p85)
    print(
        "fixed weights peaks data,post,model:",
        [(P[np.argmax(p)], p.max(), p[i85]) for p in (pw, post, model)],
    )
    print(
        "at 85, joint improvement after orbital nuisance and largest residual feature:",
        p85[i85],
        P[mx],
        p85[mx],
    )
    # Finite-sample check of a second sinusoid; refit the 477 d template for every frequency and every synthetic vector.
    sd = np.hypot(s, j)
    v, _, _ = linear(X, y, sd)
    rr = (y - X @ v) / sd
    z = spectra(t, sd, X, P)
    real = z(rr)[:, 0].max()
    rng = np.random.default_rng(1285)
    B = 2000
    for gap in (0, 1.0):
        g = groups(t, gap)
        Z = rr[:, None] * rng.choice([-1, 1], (g.max() + 1, B))[g]
        maxima = np.concatenate(
            [z(block).max(axis=0) for block in np.array_split(Z, 20, axis=1)]
        )
        print(
            "largest residual peak same-grid wild at jitter",
            j,
            "gap",
            gap,
            "visits",
            g.max() + 1,
            "real",
            real,
            "exceedences",
            np.sum(maxima >= real),
            B,
        )
    # One-observatory fit of the pre-specified orbital template, clustered residual sign test under the constant-velocity null.
    g = groups(t, 1.0)
    snull = np.hypot(s, null[3])
    g0 = linear(U, y, snull)[0][0]
    res = (y - g0) / snull
    ft = f / snull
    u = 1 / snull
    ft -= u * np.dot(u, ft) / np.dot(u, u)
    ft /= np.linalg.norm(ft)
    target = abs(ft @ res)
    sim = abs(ft @ (res[:, None] * rng.choice([-1, 1], (g.max() + 1, 20000))[g]))
    print(
        "fixed 477 template null block: exc, draws, groups",
        np.sum(sim >= target),
        sim.size,
        g.max() + 1,
    )
    corr = np.eye(19)
    tri = np.tril_indices(19, -1)
    corr[tri] = np.fromstring(row["correlations"].strip("{}()"), sep=",")
    corr = corr + corr.T - np.eye(19)
    idx = [12, 11, 15, 13]
    cor = corr[np.ix_(idx, idx)]
    err = np.array([float(row[k + "_error"]) for k in keys])
    C = cor * err[:, None] * err
    print("corr(P,e,omega,T)", cor)
    rng = np.random.default_rng(2014)
    tg = 56759.47 + 2400000.5 - 2455197.5 - EPOCH
    sd = np.hypot(s, j)
    b, _, _ = linear(X, y, sd)
    print(
        "GALAH central, jitter profiled:", b[0] + b[1] * shape(np.array([tg]), par)[0]
    )
    for correlated in (False, True):
        samples = rng.multivariate_normal(
            par, C if correlated else np.diag(err**2), 12000
        )
        samples = samples[(samples[:, 1] > 0) & (samples[:, 1] < 1)]
        preds = []
        for p in samples:
            vals = shape(np.r_[t, tg], p)
            x = np.c_[U, vals[:-1]]
            b, c, _ = linear(x, y, sd)
            b = rng.multivariate_normal(b, c)
            preds.append(b[0] + b[1] * vals[-1])
        print(
            "GALAH model velocity q2.5/16/50/84/97.5 cov=",
            correlated,
            np.percentile(preds, [2.5, 16, 50, 84, 97.5]),
        )


if __name__ == "__main__":
    main()
