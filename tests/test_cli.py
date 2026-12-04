"""The command line: `check`, `system` and the cheap parts of `reproduce`."""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

import dr4_multiples
from dr4_multiples import catalog, live

TYC = "5448465052078103040"


def test_system_tyc7188_has_seven_stars(cli):
    """Test (b)."""
    res = cli("system", TYC)
    assert res.returncode == 0
    assert "Candidate system 1 of 244" in res.stdout
    assert "Stars counted: 7" in res.stdout
    assert catalog.LINE_AUTOMATIC not in res.stdout


def test_system_json(cli):
    res = cli("system", TYC, "--json")
    assert res.returncode == 0
    rec = json.loads(res.stdout)
    assert rec["stars_counted"] == 7
    assert rec["central_star"] == TYC
    assert [m["stars_counted"] for m in rec["members"]] == [3, 1, 2, 1]
    assert [m["count_basis"] for m in rec["members"]] == [
        "two orbits", "single source", "one orbit", "listed in nss_resolved_pair"]
    assert [m["role"] for m in rec["members"]] == [
        "central star", "neighbour", "neighbour", "resolved pair partner"]


def test_unknown_id_fails(cli):
    """Test (c)."""
    res = cli("system", "123")
    assert res.returncode != 0
    assert res.stdout == ""
    assert "is not a member of any of the candidate systems" in res.stderr


def test_bad_id_fails(cli):
    res = cli("system", "TYC-7188")
    assert res.returncode == 2
    assert "must be a number" in res.stderr


def test_check_passes(cli):
    """Test (d)."""
    res = cli("check")
    assert res.returncode == 0
    assert res.stdout.strip().splitlines()[-1] == "All numbers agree."


def test_every_member_finds_its_system(root):
    rows = catalog.read_list(root)
    assert len(rows) == 501
    assert len({r["system"] for r in rows}) == 244
    for r in rows:
        mine = catalog.find_rows(rows, r["member"])
        rec = catalog.system_record(mine, r["member"], n_systems=244)
        assert rec["system_number"] == int(r["system"])
        assert rec["stars_counted"] == int(r["n_bodies"])
        assert rec["stars_counted"] == sum(m["stars_counted"] for m in rec["members"])
        assert rec["central_star"] == r["primary"]
        assert r["member"] in [m["gaia_dr4_source_id"] for m in rec["members"]]
        if rec["system_number"] in (1, 2):
            assert rec["vetting"] == catalog.LINE_HAND_CHECKED
        else:
            assert rec["vetting"] == catalog.LINE_AUTOMATIC == "automatic selection, not checked one by one"


def test_flags(root):
    rows = catalog.read_list(root)
    recs = [catalog.member_record(r) for r in rows]
    assert sum("unreliable astrometry" in m["flags"] for m in recs) == 18
    assert sum("acceleration only" in m["flags"] for m in recs) == 5
    assert sum(m["role"] == "central star" for m in recs) == 244
    assert sum(m["role"] == "resolved pair partner" for m in recs) == 5


def test_text_names_the_asked_member(cli):
    res = cli("system", "5448465189517583232")
    assert res.returncode == 0
    assert "Stars counted: 7" in res.stdout
    assert "Asked for: Gaia DR4 5448465189517583232 (resolved pair partner)" in res.stdout


def test_automatic_line_in_text(cli):
    res = cli("system", "1307088226122459904")
    assert res.returncode == 0
    assert "Stars counted: 5" in res.stdout
    assert "If acceleration alone adds no star: 4 stars" in res.stdout
    assert "Note: automatic selection, not checked one by one" in res.stdout


def test_version_matches_pyproject(root, cli):
    text = (root / "pyproject.toml").read_text()
    version = re.search(r'^version = "([^"]+)"', text, re.M).group(1)
    assert version == dr4_multiples.__version__
    assert cli("--version").stdout.strip() == f"dr4-multiples {version}"


def test_installed_command(root):
    """The `dr4-multiples` command declared in [project.scripts]."""
    exe = Path(sys.executable).parent / "dr4-multiples"
    if not exe.exists():
        pytest.skip("the package is not installed in this environment")
    res = subprocess.run([str(exe), "system", TYC], cwd=root, capture_output=True, text=True)
    assert res.returncode == 0
    assert "Stars counted: 7" in res.stdout


def test_works_from_another_folder(root, tmp_path):
    env = dict(os.environ, DR4_MULTIPLES_ROOT=str(root))
    res = subprocess.run([sys.executable, "-m", "dr4_multiples", "system", TYC],
                         cwd=tmp_path, env=env, capture_output=True, text=True)
    assert res.returncode == 0
    assert "Stars counted: 7" in res.stdout


def test_reproduce_list(cli):
    res = cli("reproduce", "--list")
    assert res.returncode == 0
    assert "(in selection) bash run_all.sh" in res.stdout


def _tree_state(root):
    state = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in (".git", ".venv", "__pycache__", ".pytest_cache")]
        for name in filenames:
            p = Path(dirpath) / name
            st = p.stat()
            state[str(p)] = (st.st_size, st.st_mtime_ns)
    return state


def test_reproduce_novelty_part_leaves_the_tree_alone(root, cli):
    """One cheap part end to end: outputs identical, number check passes, nothing written to the repository."""
    before = _tree_state(root)
    res = cli("reproduce", "--part", "novelty", "--strict")
    assert res.returncode == 0, res.stdout + res.stderr
    assert "differ: 0, new: 0" in res.stdout
    assert "check_paper_numbers.py: ok" in res.stdout
    assert "All numbers agree." in res.stdout
    assert _tree_state(root) == before


def test_live_cache_must_be_outside_the_repository(root):
    """Refused before any query is sent."""
    with pytest.raises(live.LiveError):
        live.live_system(root, TYC, root / "live-cache")
    assert not (root / "live-cache").exists()
