"""A period ranking under other choices of inner orbit/noise and reciprocal alias tests."""

import numpy as np
from scipy.signal import find_peaks
from velocity_a import IN0, AUTHOR, OUT, T, Y, nd, ns, errors, matrix


def main():
    pgrid = np.geomspace(40, 2500, 3000)
    arg = 2 * np.pi * T[None, :] / pgrid[:, None]
    trig = np.stack((np.cos(arg), np.sin(arg)), axis=-1)
    for tag, inn, jd, js in [
        ("published", AUTHOR, 3.25, 1.0),
        ("Gaia inner only", IN0, 3.25, 1.0),
        (
            "inner from null, published weights",
            [17.43831262, 0.20793597, 12.7866976, 0.32582973],
            3.25,
            1.0,
        ),
        (
            "inner and weights from null",
            [17.43831262, 0.20793597, 12.7866976, 0.32582973],
            4.25,
            1.4,
        ),
        ("measured jitter at fitted orbit", AUTHOR, 3.5, 0.2),
        ("both equal jitter", IN0, 3.0, 3.0),
    ]:
        s = np.sqrt(errors**2 + np.r_[np.full(2 * nd, jd**2), np.full(ns, js**2)])
        Q = np.linalg.qr(matrix(inn) / s[:, None])[0]
        z = trig / s[None, :, None]
        z -= Q @ (Q.T @ z)
        proj = np.linalg.qr(z)[0]
        r = Y / s - Q @ (Q.T @ (Y / s))
        p = np.sum((proj.transpose(0, 2, 1) @ r) ** 2, axis=1)
        ix = find_peaks(p)[0]
        ix = ix[np.argsort(-p[ix])[:4]]
        print(
            tag,
            np.round(np.c_[pgrid[ix], p[ix]], 2),
            "near 505",
            p[np.argmin(abs(pgrid - OUT[0]))],
        )
        if tag == "published":
            for i in ix[:3]:
                fit = proj[i] @ (proj[i].T @ r)
                response = np.sum((proj.transpose(0, 2, 1) @ fit) ** 2, axis=1)
                print(
                    "injected best fitting sinusoid",
                    pgrid[i],
                    "relative response at [500,52.63,46.1]",
                    [
                        round(response[np.argmin(abs(pgrid - k))] / response.max(), 3)
                        for k in (500.0, 52.63, 46.1)
                    ],
                )


if __name__ == "__main__":
    main()
