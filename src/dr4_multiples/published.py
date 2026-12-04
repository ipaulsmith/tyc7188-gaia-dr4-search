"""Import the rule functions of the published scripts instead of copying them.

Imported as they are, from `selection/`:

- `crit.py`           the pair rule (`check`, `MAIN`)
- `gtap.py`           access to the Gaia archive with a cache on disk
- `s2_neighbours.py`  cone search (`run_cones`, `angsep`, `COLS`)
- `s4_count.py`       star counting (`bodies`, `count`, `TRI`)

`s4_count.py` reads its two inputs from module globals (`info`, and the pair list
through `systems()`). `counting()` below swaps these two globals for the duration
of a call, so the published counting code runs on any pair list and any NSS data,
not only on the files in `selection/out/`.

The scripts `s1`, `s3`, `s4_nss` and `s9` cannot be imported: they do their work,
and write files, at import time. The parts of them that this package needs are
re-implemented in `rules.py` and in `live.py`, and the tests prove them equal to
the published outputs.
"""
from __future__ import annotations

import contextlib
import importlib
import sys
from pathlib import Path
from types import SimpleNamespace

NAMES = ("crit", "gtap", "s2_neighbours", "s4_count")
_loaded: dict[str, SimpleNamespace] = {}


def load(root: Path) -> SimpleNamespace:
    """Import the four published modules from `<root>/selection` and return them."""
    sel = (Path(root) / "selection").resolve()
    key = str(sel)
    if key in _loaded:
        return _loaded[key]
    old_flag = sys.dont_write_bytecode
    sys.dont_write_bytecode = True  # no __pycache__ inside the published tree
    sys.path.insert(0, key)
    try:
        mods = {}
        for name in NAMES:
            mod = importlib.import_module(name)
            origin = Path(getattr(mod, "__file__", "")).resolve()
            if origin.parent != sel:
                raise ImportError(
                    f"module '{name}' was imported from {origin}, expected {sel / (name + '.py')}"
                )
            mods[name] = mod
    finally:
        sys.path.remove(key)
        sys.dont_write_bytecode = old_flag
    ns = SimpleNamespace(**mods)
    _loaded[key] = ns
    return ns


@contextlib.contextmanager
def counting(root: Path, info: dict, pairs: list | None = None):
    """Run the published `s4_count` on the given NSS data and pair list.

    info:  {source_id: {"multi": [...], "two": [...], "acc": [...], "ecl": [...], "rp": [...], ...}}
    pairs: list of dicts with the keys `a_id` and `b_id` (accepted pairs).
    """
    s4 = load(root).s4_count
    saved = (s4.info, s4.systems)
    s4.info = info
    if pairs is not None:
        s4.systems = lambda variant: pairs
    try:
        yield s4
    finally:
        s4.info, s4.systems = saved


@contextlib.contextmanager
def archive(root: Path, cache: Path, fresh: bool = False):
    """The published `gtap` and `s2_neighbours`, with cache and query log moved to `cache`.

    fresh=True asks the archive again even if the answer is in the cache.
    """
    mods = load(root)
    gtap = mods.gtap
    saved = (gtap.RAW, gtap.LOG, gtap.FRESH)
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    gtap.RAW = str(cache)
    gtap.LOG = str(cache / "queries.jsonl")
    gtap.FRESH = bool(fresh)
    try:
        yield mods
    finally:
        gtap.RAW, gtap.LOG, gtap.FRESH = saved
