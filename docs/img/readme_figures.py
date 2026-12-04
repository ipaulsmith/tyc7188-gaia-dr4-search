"""Dark versions of Figures 1, 2 and 3 for the README.

Question: how do the figures of the paper look on GitHub's dark page?
The README shows preprint/fig1.png, fig2.png and fig3.png to readers who use the
light theme, and the files written here to readers who use the dark theme.

Steps: for each of preprint/fig1.py, fig2.py and fig3.py, read the script, swap its
two colour constants (INK, the colour of text and lines, and SURF, the background)
for light text on GitHub's dark background, paint the plot area the same dark colour,
send the PNG to this folder and skip the
PDF, then run it. Nothing else in the scripts changes: the data, the computation and
the layout are those of the paper figures.

Inputs: preprint/fig1.py, fig2.py, fig3.py and the data they read.
Outputs: docs/img/fig1-dark.png, fig2-dark.png, fig3-dark.png.
Run: python docs/img/readme_figures.py   (from the repository root)
"""
import os
import re

import matplotlib

HERE = os.path.dirname(os.path.abspath(__file__))
PREPRINT = os.path.join(HERE, "..", "..", "preprint")
INK, SURF = "#e6edf3", "#0d1117"  # text colour and page colour of GitHub's dark theme
matplotlib.rcParams["axes.facecolor"] = SURF  # the paper scripts keep matplotlib's white plot area


def one(pattern, repl, text, name):
    new, n = re.subn(pattern, repl, text)
    if n != 1:
        raise SystemExit(f"{name}: expected one match of {pattern!r}, found {n}")
    return new


for k in (1, 2, 3):
    name = f"fig{k}.py"
    path = os.path.abspath(os.path.join(PREPRINT, name))
    src = open(path).read()
    src = one(r'(INK, SURF = .*)"#0b0b0b", "#ffffff"', rf'\1"{INK}", "{SURF}"', src, name)
    src = one(rf'fig\.savefig\(__file__\.replace\("{name}", "fig{k}\.png"\)',
              f'fig.savefig({os.path.join(HERE, f"fig{k}-dark.png")!r}', src, name)
    src = one(rf'fig\.savefig\(__file__\.replace\("{name}", "fig{k}\.pdf"\).*\n', "", src, name)
    exec(compile(src, path, "exec"), {"__file__": path, "__name__": "__main__"})
    print(f"fig{k}-dark.png")
