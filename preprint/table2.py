"""Table 2 of the paper: the 35 candidate systems with five or more stars.
Reads ../candidates_final.csv (package root) and prints the LaTeX rows.
Run: python table2.py
"""
import csv
import os

here = os.path.dirname(os.path.abspath(__file__))
path = os.path.join(here, "..", "candidates_final.csv")
if not os.path.exists(path):
    path = os.path.join(here, "..", "selection", "out", "candidates_final.csv")
rows = [r for r in csv.DictReader(open(path, encoding="utf-8")) if r["role"] == "primary" and int(r["n_bodies"]) >= 5]
cells = []
for r in rows:
    mark = ""
    if r["n_bodies_without_acceleration"] != r["n_bodies"]:
        mark = "$^{a}$"
    if r["n_bodies_after_cleaning"] != r["n_bodies"]:
        mark = "$^{b}$"
    if r["primary"] == "1475763102349388032":  # HIP 66514: five after a check (Section 2.4)
        mark = "$^{c}$"
    cells.append("%s%s & %s & %.2f & %.1f" % (r["n_bodies"], mark, r["primary"], float(r["parallax"]), float(r["G"])))
half = (len(cells) + 1) // 2
for i in range(half):
    right = cells[i + half] if i + half < len(cells) else " & & & "
    print("%s & %s \\\\" % (cells[i], right))
