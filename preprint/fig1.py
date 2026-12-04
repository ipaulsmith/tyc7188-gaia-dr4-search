"""Figure 1 (sky chart, North up, East left): where the seven stars are and how the two groups move.
Positions and proper motions: Gaia DR4 (gaia_source, nss_resolved_pair).
Group centres of mass: A + 0.17 (B - A), C + 0.25 (D - C).
Run: python fig1.py  ->  fig1.png, fig1.pdf
"""
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, SURF = "#2a78d6", "#eb6834", "#0b0b0b", "#ffffff"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                     "xtick.minor.visible": True, "ytick.minor.visible": True})

S = {  # ra, dec (deg), pmra, pmdec (mas/yr)
    "A": (156.27473482284108, -32.76325447870058, -102.24670295692508, 33.415682998069926),
    "B": (156.27497699081383, -32.762761699587045, -94.58464257859552, 28.03855474615218),
    "C": (156.29737567211353, -32.73794919276269, -103.54834430408226, 34.9114697968575),
    "D": (156.2975173942329, -32.73795982595694, -91.85748503018824, 23.556412755059267),
}
DC_PM = (11.972, -11.069)  # D minus C, nss_resolved_pair


def off(a, b):
    """offset of b from a in arcsec: east, north"""
    dec0 = math.radians(S[a][1])
    return ((S[b][0] - S[a][0]) * math.cos(dec0) * 3600, (S[b][1] - S[a][1]) * 3600)


xB, yB = off("A", "B")
xC, yC = off("A", "C")
xD, yD = off("C", "D")
pmAB = (S["A"][2] + 0.17 * (S["B"][2] - S["A"][2]), S["A"][3] + 0.17 * (S["B"][3] - S["A"][3]))
pmCD = (S["C"][2] + 0.25 * DC_PM[0], S["C"][3] + 0.25 * DC_PM[1])
YEARS = 1000
print("offsets B-A %.3f %.3f | C-A %.2f %.2f (%.1f) | D-C %.3f %.3f" % (xB, yB, xC, yC, math.hypot(xC, yC), xD, yD))
print("group motion AB %.2f %.2f | CD %.2f %.2f mas/yr" % (*pmAB, *pmCD))

fig = plt.figure(figsize=(7.2, 3.9), facecolor=SURF)
ax = fig.add_axes([0.085, 0.14, 0.57, 0.80])
axA = fig.add_axes([0.745, 0.567, 0.215, 0.397])
axC = fig.add_axes([0.745, 0.14, 0.215, 0.397])
AU = 1000 / 17.668  # au per arcsec at the parallax of A

# main panel: two groups and their motion over 1000 years
for (x, y), pm, col in (((0, 0), pmAB, BLUE), ((xC, yC), pmCD, ORANGE)):
    dx, dy = pm[0] * YEARS / 1000, pm[1] * YEARS / 1000
    ax.annotate("", xy=(x + dx, y + dy), xytext=(x, y),
                arrowprops=dict(arrowstyle="-|>", color=col, lw=2, shrinkA=5, shrinkB=0, mutation_scale=14))
    ax.plot([x], [y], "o", ms=10, color=col, mec=SURF, mew=2, zorder=5)
ax.text(0, -9, "Group A+B\n4 stars", ha="center", va="top", color=INK, fontsize=10, fontweight="bold",
        linespacing=1.25)
ax.text(xC - 4, yC + 9, "Group C+D\n3 stars", ha="right", va="bottom", color=INK, fontsize=10,
        fontweight="bold", linespacing=1.25)
ax.plot([0, xC], [0, yC], ls=(0, (2, 3)), color=INK, lw=1, zorder=1)
ax.text(xC / 2 - 14, yC / 2 - 2, "114 arcsec\n6450 au", ha="left", va="center", color=INK, linespacing=1.25)
ax.text(-48, 76, "proper motion\nin 1000 years", ha="center", va="center", color=INK, linespacing=1.25)
ax.set_xlim(125, -125)
ax.set_ylim(-42, 148)
ax.set_aspect("equal")
ax.set_xlabel(r"$\Delta\alpha\,\cos\delta$ (arcsec)")
ax.set_ylabel(r"$\Delta\delta$ (arcsec)")
# compass, as on finding charts: North up, East left
ax.annotate("", xy=(-108, -8), xytext=(-108, -32), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1))
ax.annotate("", xy=(-84, -32), xytext=(-108, -32), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1))
ax.text(-108, -5, "N", ha="center", va="bottom", color=INK)
ax.text(-81, -32, "E", ha="right", va="center", color=INK)
ax.set_xticks([100, 50, 0, -50, -100])
ax.set_yticks([0, 50, 100])


# zoom panels (same orientation, East to the left)
def zoom(a, pts, half, bar, title):
    for (x, y, col, lab, ha, va, dx, dy) in pts:
        a.plot([x], [y], "o", ms=10, color=col, mec=SURF, mew=2, zorder=5)
        a.text(x + dx, y + dy, lab, ha=ha, va=va, color=INK)
    cx = sum(p[0] for p in pts) / 2
    cy = sum(p[1] for p in pts) / 2
    a.set_xlim(cx + half, cx - half)
    a.set_ylim(cy - half, cy + half)
    a.set_aspect("equal")
    a.set_xticks([])
    a.set_yticks([])
    x0 = cx - half * 0.88
    a.plot([x0 + bar, x0], [cy - half * 0.84] * 2, color=INK, lw=2, solid_capstyle="butt")
    a.text(x0, cy - half * 0.76, "%g arcsec = %.0f au" % (bar, bar * AU), ha="right", va="bottom", color=INK)
    a.text(cx + half * 0.92, cy + half * 0.90, title, ha="left", va="top", color=INK, fontweight="bold")


zoom(axA, [(0, 0, BLUE, "A (3 stars)", "right", "center", 0.25, 0),
           (xB, yB, BLUE, "B (1 star)", "left", "center", -0.25, 0)], 2.1, 1.0, "Zoom on A+B")
zoom(axC, [(0, 0, ORANGE, "C (2 stars)", "center", "top", 0, -0.07),
           (xD, yD, ORANGE, "D (1 star)", "center", "bottom", 0, 0.07)], 0.6, 0.2, "Zoom on C+D")

fig.savefig(__file__.replace("fig1.py", "fig1.png"), dpi=200, facecolor=SURF)
fig.savefig(__file__.replace("fig1.py", "fig1.pdf"), facecolor=SURF)
