from __future__ import annotations

import csv
import json
import socket
import subprocess
import sys

import pytest

from dr4_multiples import paths, published

ARCHIVE_HOST = "gea.esac.esa.int"


@pytest.fixture(scope="session")
def root():
    return paths.find_root()


@pytest.fixture(scope="session")
def mods(root):
    return published.load(root)


@pytest.fixture(scope="session")
def out_dir(root):
    return root / "selection" / "out"


@pytest.fixture(scope="session")
def read_csv():
    def _read(path):
        with open(path, newline="") as f:
            return list(csv.DictReader(f))
    return _read


@pytest.fixture(scope="session")
def nss_info(out_dir):
    with open(out_dir / "t4_info.json") as f:
        return json.load(f)


@pytest.fixture(scope="session")
def cli(root):
    """Run the command line of the installed package: `python -m dr4_multiples ...`."""
    def _run(*args):
        return subprocess.run([sys.executable, "-m", "dr4_multiples", *args],
                              cwd=root, capture_output=True, text=True)
    return _run


@pytest.fixture(scope="session")
def network():
    """Skip the test if the Gaia archive cannot be reached."""
    try:
        socket.create_connection((ARCHIVE_HOST, 443), timeout=10).close()
    except OSError as e:
        pytest.skip(f"no connection to {ARCHIVE_HOST}: {e}")
