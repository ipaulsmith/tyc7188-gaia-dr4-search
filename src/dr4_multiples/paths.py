"""Where the published package lives on disk, and where live answers are cached."""
from __future__ import annotations

import os
from pathlib import Path

ENV_ROOT = "DR4_MULTIPLES_ROOT"
ENV_CACHE = "DR4_MULTIPLES_CACHE"

# Files that mark the top folder of the published package.
MARKERS = ("candidates_final.csv", "check_paper_numbers.py", os.path.join("selection", "crit.py"))


class RootNotFound(RuntimeError):
    """The folder with the published package was not found."""


def is_root(path: Path) -> bool:
    return all((path / m).is_file() for m in MARKERS)


def find_root(start: str | os.PathLike | None = None) -> Path:
    """Return the top folder of the published package.

    Order: the explicit argument, the environment variable DR4_MULTIPLES_ROOT,
    the current folder and its parents, the folders above this file (this is
    what makes an editable install work from any folder).
    """
    if start is not None:
        p = Path(start).expanduser().resolve()
        if is_root(p):
            return p
        raise RootNotFound(f"{p} is not the package folder (expected {', '.join(MARKERS)})")
    env = os.environ.get(ENV_ROOT)
    if env:
        p = Path(env).expanduser().resolve()
        if is_root(p):
            return p
        raise RootNotFound(f"{ENV_ROOT}={env} is not the package folder (expected {', '.join(MARKERS)})")
    here = Path.cwd().resolve()
    for p in (here, *here.parents):
        if is_root(p):
            return p
    for p in Path(__file__).resolve().parents:
        if is_root(p):
            return p
    raise RootNotFound(
        "The package folder was not found. Run the command inside the repository folder, "
        f"or pass --root, or set {ENV_ROOT}."
    )


def cache_dir(explicit: str | os.PathLike | None = None) -> Path:
    """Folder for answers of the Gaia archive in live mode. Always outside the repository."""
    if explicit:
        return Path(explicit).expanduser().resolve()
    env = os.environ.get(ENV_CACHE)
    if env:
        return Path(env).expanduser().resolve()
    base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return Path(base) / "dr4-multiples"


def is_inside(path: Path, parent: Path) -> bool:
    try:
        path.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False
