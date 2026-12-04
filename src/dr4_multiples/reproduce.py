"""`reproduce`: re-run the commands of the paper in a temporary copy and compare the outputs.

The commands are the ones listed in the README section "Reproduce the paper step by step".
The repository tree is never written to: the files are copied to a temporary folder, the
commands run there, and each file they write is compared, byte by byte, with the
committed one.
"""
from __future__ import annotations

import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

SUMS_FILE = "SHA256SUMS"

# (part, working folder, command, file that takes stdout or None)
# "{py}" is replaced by the running Python interpreter.
COMMANDS = [
    ("search", "selection", ["bash", "run_all.sh"], None),
    ("check2", "check2", ["{py}", "check2_epoch_fit.py"], "check2_out.txt"),
    ("check2", "check2", ["{py}", "check2_rv85.py"], "check2_rv85_out.txt"),
    ("orbits_extra", "orbits_extra", ["{py}", "scripts/e1_astrometry.py"], "out/e1_astrometry.txt"),
    ("orbits_extra", "orbits_extra", ["{py}", "scripts/e2_rv.py"], "out/e2_rv.txt"),
    ("recheck", "recheck", ["{py}", "astrometry.py"], "astrometry_out.txt"),
    ("recheck", "recheck", ["{py}", "velocity_a.py"], "velocity_a_out.txt"),
    ("recheck", "recheck", ["{py}", "velocity_c.py"], "velocity_c_out.txt"),
    ("recheck", "recheck", ["{py}", "period_controls.py"], "period_controls_out.txt"),
    ("recheck", ".", ["{py}", "recheck/parallax_scan_terms.py"], "recheck/parallax_scan_terms_out.txt"),
    ("novelty", "novelty", ["{py}", "scripts/compare_dr.py"], None),
    ("figures", "preprint", ["{py}", "fig1.py"], None),
    ("figures", "preprint", ["{py}", "fig2.py"], None),
    ("figures", "preprint", ["{py}", "fig3.py"], None),
    ("figures", "preprint", ["{py}", "stability.py"], None),
]
PARTS = ["search", "check2", "orbits_extra", "recheck", "novelty", "figures"]

# The README does not save the output of this command, but the package holds it.
# The printed text is compared with the committed file.
PRINTED = {("preprint", "stability.py"): "preprint/stability_out.txt"}

# Figure files carry a creation date and library version inside, so they are
# reported apart and do not count as a difference of results.
FIGURE_SUFFIXES = (".png", ".pdf")


def published_files(root: Path) -> list:
    """Paths listed in the root SHA256SUMS: every tracked file of the repository except that list."""
    out = []
    for line in (root / SUMS_FILE).read_text().splitlines():
        if line.strip():
            out.append(line.split(None, 1)[1].strip())
    return out


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _snapshot(tree: Path) -> dict:
    snap = {}
    for dirpath, dirnames, filenames in os.walk(tree):
        dirnames[:] = [d for d in dirnames if d != "__pycache__"]
        for name in filenames:
            p = Path(dirpath) / name
            st = p.stat()
            snap[str(p.relative_to(tree))] = (st.st_size, st.st_mtime_ns)
    return snap


def _numpy_major():
    try:
        import numpy
    except ImportError:
        return None
    return int(numpy.__version__.split(".")[0])


def describe() -> str:
    lines = []
    for part in PARTS:
        lines.append(f"{part}:")
        for p, cwd, cmd, out in COMMANDS:
            if p == part:
                text = " ".join("python" if c == "{py}" else c for c in cmd)
                lines.append(f"  (in {cwd}) {text}" + (f" > {out}" if out else ""))
    lines.append("then: python check_paper_numbers.py")
    return "\n".join(lines)


def run(root: Path, parts: list | None = None, keep: bool = False, strict: bool = False,
        out=sys.stdout) -> int:
    """Run the chosen parts. Returns 0 if every command ran, results agree and the number check passed."""
    root = Path(root)
    parts = list(parts) if parts else list(PARTS)
    say = lambda text="": print(text, file=out, flush=True)

    if "search" in parts and (_numpy_major() or 0) >= 2:
        say("Stopped: numpy 2 is installed. With numpy 2 the step selection/s7_tyc_field.py writes its")
        say("query differently, misses the cached answer and would query the Gaia archive.")
        say("Install the pinned versions (pip install -r requirements.txt) or run the other parts with --part.")
        return 2

    t0 = time.perf_counter()
    work = Path(tempfile.mkdtemp(prefix="dr4-multiples-"))
    files = published_files(root)
    for rel in files + [SUMS_FILE]:
        dst = work / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(root / rel, dst)
    say(f"Working copy: {work} ({len(files) + 1} files, {time.perf_counter() - t0:.1f} s)")
    say(f"Python: {sys.executable}")

    env = dict(os.environ, PY=sys.executable, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    failed, total = [], dict(identical=0, differ=[], new=[], figures_differ=[])
    times = {}
    for part in parts:
        before = _snapshot(work)
        printed_differ = []
        t_part = time.perf_counter()
        for p, cwd, cmd, stdout_file in COMMANDS:
            if p != part:
                continue
            argv = [sys.executable if c == "{py}" else c for c in cmd]
            label = " ".join(cmd).replace("{py}", "python")
            t_cmd = time.perf_counter()
            target = (work / cwd / stdout_file) if stdout_file else None
            with (open(target, "w") if target else open(os.devnull, "w")) as sink:
                capture = (cwd, cmd[-1]) in PRINTED
                res = subprocess.run(argv, cwd=work / cwd, env=env, text=True,
                                     stdout=subprocess.PIPE if capture else sink, stderr=subprocess.PIPE)
            dt = time.perf_counter() - t_cmd
            say(f"[{part}] {label}: {'ok' if res.returncode == 0 else 'FAILED'} ({dt:.1f} s)")
            if res.returncode != 0:
                failed.append(f"{part}: {label}")
                for line in (res.stderr or "").strip().splitlines()[-5:]:
                    say(f"    {line}")
                continue
            if capture:
                rel = PRINTED[(cwd, cmd[-1])]
                if res.stdout != (root / rel).read_text():
                    printed_differ.append(f"{rel} (printed text)")
        times[part] = time.perf_counter() - t_part
        after = _snapshot(work)
        written = sorted(rel for rel, st in after.items() if before.get(rel) != st)
        same, differ, figs, new = 0, list(printed_differ), [], []
        for rel in written:
            ref = root / rel
            if not ref.is_file() or rel not in files:
                new.append(rel)
            elif _sha(work / rel) == _sha(ref):
                same += 1
            elif rel.endswith(FIGURE_SUFFIXES):
                figs.append(rel)
            else:
                differ.append(rel)
        say(f"[{part}] files written: {len(written)}, identical to the committed ones: {same}, "
            f"differ: {len(differ)}, new: {len(new)}, "
            f"figure files that differ: {len(figs)}; time {times[part]:.1f} s")
        for rel in differ:
            say(f"    differs: {rel}")
        for rel in new:
            say(f"    new (not in the package): {rel}")
        for rel in figs:
            say(f"    figure differs in bytes: {rel}")
        total["identical"] += same
        total["differ"] += differ
        total["new"] += new
        total["figures_differ"] += figs

    t_check = time.perf_counter()
    res = subprocess.run([sys.executable, "check_paper_numbers.py"], cwd=work, env=env, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    last = (res.stdout or "").strip().splitlines()[-1:] or [""]
    say(f"[numbers] python check_paper_numbers.py: {'ok' if res.returncode == 0 else 'FAILED'} "
        f"({time.perf_counter() - t_check:.1f} s): {last[0]}")
    if res.returncode != 0:
        failed.append("numbers: check_paper_numbers.py")
        for line in (res.stdout or "").splitlines():
            if "FAIL" in line:
                say(f"    {line}")

    say()
    say(f"Summary: {total['identical']} files identical, {len(total['differ'])} differ, "
        f"{len(total['new'])} new, "
        f"{len(total['figures_differ'])} figure files differ in bytes; "
        f"commands failed: {len(failed)}; total time {time.perf_counter() - t0:.1f} s")
    if keep:
        say(f"Working copy kept: {work}")
    else:
        shutil.rmtree(work, ignore_errors=True)
    if failed:
        return 1
    if strict and (total["differ"] or total["new"] or total["figures_differ"]):
        return 1
    return 0
