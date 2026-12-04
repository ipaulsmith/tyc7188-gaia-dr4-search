"""Test (e): the live answer from the Gaia archive equals the answer from the published list.

These tests query the public Gaia archive (read only). They are skipped when the
archive cannot be reached. Run only them with:  pytest -m live
Leave them out with:                            pytest -m "not live"
"""
from __future__ import annotations

import pytest

from dr4_multiples import catalog, live

pytestmark = pytest.mark.live

CENTRAL_STARS = [
    "5448465052078103040",  # TYC 7188-1606-1, system 1, 7 stars
    "1475763102349388032",  # system 2, 6 stars
    "1154804727507074304",  # system 3, 5 stars
    "1307088226122459904",  # system 4, 5 stars, one member counted for acceleration only
]


@pytest.fixture(scope="module")
def cache(tmp_path_factory):
    return tmp_path_factory.mktemp("gaia-archive-cache")


@pytest.mark.parametrize("source_id", CENTRAL_STARS)
def test_live_equals_published(root, network, cache, source_id):
    want = catalog.lookup(root, source_id)
    got = live.live_system(root, source_id, cache)
    assert got["stars_counted"] == want["stars_counted"]
    assert got["members"] == want["members"]
    for key in ("central_star", "stars_counted_without_unreliable_members",
                "stars_counted_without_acceleration_only", "vetting"):
        assert got[key] == want[key], key
    assert got["in_paper_sample"] is True
    assert got["published_system_number"] == want["system_number"]
    assert not got["no_wide_companion"]
    assert got["archive_queries_sent"] > 0  # the cache folder is new, so the answers are from the archive
    assert not catalog_file_in(cache, root)


def catalog_file_in(cache, root):
    """True if the cache folder is inside the repository."""
    try:
        cache.resolve().relative_to(root.resolve())
        return True
    except ValueError:
        return False


def test_live_member_that_is_not_a_central_star(root, network, cache):
    """Star B of TYC 7188-1606-1: in the list as a neighbour, not one of the 2077 central stars."""
    got = live.live_system(root, "5448465052078627584", cache)
    assert got["in_paper_sample"] is False
    assert got["published_system_number"] == 1
    assert got["vetting"] == catalog.LINE_AUTOMATIC
    assert any("not a central star of the paper" in n for n in got["notes"])

