"""Stability limit for the 505 d orbit around the 17.4 d pair in A.
Criterion of Mardling & Aarseth (2001) in the form of Tokovinin (2018, ApJS 235, 6, eq. 3):
a_out/a_in >= R0 = 2.8 (1+q_out)^(1/15) (1+e_out)^0.4 (1-e_out)^-1.2, coplanar orbits.
Kepler's third law turns it into a period ratio: P_out/P_in >= R0^1.5 / sqrt(1+q_out).
Orbit values: Gaia DR4 nss_multiple_orbits and nss_two_body_orbit, source 5448465052078103040.
Run: python stability.py
"""
P_OUT, E_OUT, P_IN = 504.8196, 0.44237, 17.43431


def limit(e, q):
    r0 = 2.8 * (1 + q) ** (1 / 15) * (1 + e) ** 0.4 * (1 - e) ** -1.2
    return r0 ** 1.5 / (1 + q) ** 0.5


print("observed P_out/P_in = %.2f" % (P_OUT / P_IN))
print("limit, circular outer orbit, q -> 0: %.2f" % limit(0, 0))
for q in (0.0, 0.25, 0.5, 1.0):
    print("limit, e_out = %.3f, q_out = %.2f: %.1f" % (E_OUT, q, limit(E_OUT, q)))
