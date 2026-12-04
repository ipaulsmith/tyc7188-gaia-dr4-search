"""Figure 2: hierarchy ("mobile") diagram of TYC 7188-1606-1, in the style of the
Multiple Star Catalog (Tokovinin 2018, Fig. 4). Periods and separations: Gaia DR4 (Table 1).
Run: python fig2.py  ->  fig2.png, fig2.pdf
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, SURF = "#2a78d6", "#eb6834", "#0b0b0b", "#ffffff"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})

leaves = {"Aa1": (0, BLUE), "Aa2": (1, BLUE), "Ab": (2, BLUE), "B": (3, BLUE),
          "Ca": (4.6, ORANGE), "Cb": (5.6, ORANGE), "D": (6.6, ORANGE)}
# node: (x, y, left child, right child, label, label side)
nodes = {
    "Aa": (0.5, 1, "Aa1", "Aa2", "17.4 d", "left"),
    "A": (1.25, 2, "Aa", "Ab", "505 d", "left"),
    "AB": (2.1, 3, "A", "B", "1.9 arcsec\n108 au", "left"),
    "C": (5.1, 2, "Ca", "Cb", "477 d", "right"),
    "CD": (5.85, 3, "C", "D", "0.43 arcsec\n24 au", "right"),
    "root": (3.975, 4, "AB", "CD", "114 arcsec, 6450 au", "top"),
}


def pos(name):
    return (leaves[name][0], 0) if name in leaves else nodes[name][:2]


fig = plt.figure(figsize=(7.2, 3.6), facecolor=SURF)
ax = fig.add_axes([0.02, 0.04, 0.96, 0.92])
for name, (x, y, l, r, lab, side) in nodes.items():
    (xl, yl), (xr, yr) = pos(l), pos(r)
    ax.plot([xl, xl, xr, xr], [yl, y, y, yr], color=INK, lw=1.2, zorder=1, solid_joinstyle="miter")
    ax.plot([x], [y], "o", ms=13, color=SURF, mec=INK, mew=1.2, zorder=3)
    if side == "left":
        ax.text(x - 0.28, y + 0.12, lab, ha="right", va="bottom", color=INK, linespacing=1.2)
    elif side == "right":
        ax.text(x + 0.28, y + 0.12, lab, ha="left", va="bottom", color=INK, linespacing=1.2)
    else:
        ax.text(x, y + 0.3, lab, ha="center", va="bottom", color=INK)
for name, (x, col) in leaves.items():
    ax.plot([x], [0], "o", ms=10, color=col, mec=SURF, mew=2, zorder=4)
    ax.text(x, -0.3, name, ha="center", va="top", color=INK, fontweight="bold")
ax.text(1.5, -0.85, "Group A+B", ha="center", va="top", color=INK)
ax.text(5.6, -0.85, "Group C+D", ha="center", va="top", color=INK)
ax.set_xlim(-1.3, 8.0)
ax.set_ylim(-1.3, 4.8)
ax.axis("off")
fig.savefig(__file__.replace("fig2.py", "fig2.png"), dpi=200, facecolor=SURF)
fig.savefig(__file__.replace("fig2.py", "fig2.pdf"), facecolor=SURF)
