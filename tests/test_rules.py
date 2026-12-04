"""The rule layer of the package gives the published outputs, from the cached data."""
from __future__ import annotations

import csv
import hashlib
import io

from dr4_multiples import published, rules

IMPORTED_SCRIPTS = ["selection/crit.py", "selection/gtap.py", "selection/s2_neighbours.py", "selection/s4_count.py"]


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _as_csv(rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def _file_text(path):
    with open(path, newline="") as f:
        return f.read()


def test_imported_scripts_are_the_published_ones(root):
    """The four scripts the package imports have the checksums listed in the root SHA256SUMS."""
    sums = dict(reversed(line.split(None, 1)) for line in (root / "SHA256SUMS").read_text().splitlines() if line)
    for rel in IMPORTED_SCRIPTS:
        assert _sha(root / rel) == sums[rel], rel


def test_modules_come_from_selection_folder(root, mods):
    for name in published.NAMES:
        assert getattr(mods, name).__file__ == str(root / "selection" / f"{name}.py")
    assert mods.crit.MAIN == "elbadry"


def test_pair_rule_gives_the_published_pairs(root, out_dir, read_csv):
    """select_companions over all 111 626 cone sources gives the 252 published pairs."""
    centres = {r["source_id"]: r for r in read_csv(out_dir / "t1_primaries.csv")}
    cones = {}
    n_sources = 0
    for r in read_csv(out_dir / "t2_cone_sources.csv"):
        b = {k[2:]: v for k, v in r.items() if k.startswith("b_")}
        b["sep"] = r["sep"]
        cones.setdefault(r["a_id"], []).append(b)
        n_sources += 1
    assert len(centres) == 2077
    assert n_sources == 111626
    got = []
    for a_id in sorted(cones):
        got += rules.select_companions(root, centres[a_id], cones[a_id])
    want = read_csv(out_dir / "t3_bound_elbadry.csv")
    assert len(want) == 252
    key = lambda r: (r["a_id"], r["b_id"])
    got_text = {key(r): (str(r["sep_arcsec"]), str(r["sep_au"])) for r in got}
    want_text = {key(r): (r["sep_arcsec"], r["sep_au"]) for r in want}
    assert got_text == want_text
    assert len({r["a_id"] for r in got}) == 244


def test_count_gives_the_published_systems(root, out_dir, read_csv, nss_info):
    """The published counting code, run through the package on in-memory pairs, gives the published tables."""
    pairs = [dict(a_id=r["a_id"], b_id=r["b_id"]) for r in read_csv(out_dir / "t3_bound_elbadry.csv")]
    for mode in ("old", "dedup", "noacc", "strict"):
        with published.counting(root, nss_info, pairs) as s4:
            got = s4.count("elbadry", mode)
        assert _as_csv(got) == _file_text(out_dir / f"t4_systems_elbadry_{mode}.csv"), mode


def test_counting_puts_the_globals_back(root, nss_info, mods):
    before = (mods.s4_count.info, mods.s4_count.systems)
    with published.counting(root, {}, []) as s4:
        assert s4.count("elbadry", "dedup") == []
        assert s4.bodies("1", "dedup")[0] == 1
    assert (mods.s4_count.info, mods.s4_count.systems) == before


def test_candidate_list_is_reproduced(root, out_dir, read_csv, nss_info, mods):
    """Test (a): 244 systems, 501 rows, every column of candidates_final.csv, from the cached data."""
    pairs = [dict(a_id=r["a_id"], b_id=r["b_id"]) for r in read_csv(out_dir / "t3_bound_elbadry.csv")]
    src = {}
    for path in sorted((root / "selection" / "raw").glob("s9_src_*.csv")):
        for g in read_csv(path):
            src[g["source_id"]] = g
    with published.counting(root, nss_info, pairs) as s4:
        groups = s4.count("elbadry", "dedup")
        rows = rules.candidate_rows(groups, src, s4, mods.s2_neighbours.angsep)
    assert len(groups) == 244
    assert len(rows) == 501
    want = read_csv(root / "candidates_final.csv")
    got = rules.as_text_rows(rows)
    assert {r["system"]: r["n_bodies"] for r in got} == {r["system"]: r["n_bodies"] for r in want}
    for r in got:  # the count of a system is the sum over its members
        assert int(r["n_bodies"]) == sum(int(x["bodies_from_member"]) for x in got if x["system"] == r["system"])
    assert rules.rows_to_csv(rows) == _file_text(root / "candidates_final.csv")
    assert rules.rows_to_csv(rows) == _file_text(out_dir / "candidates_final.csv")


def test_query_texts_are_the_published_ones(root):
    s4_nss = (root / "selection" / "s4_nss.py").read_text()
    for key, text in rules.NSS_QUERIES.items():
        assert f'"{key}": "{text}"' in s4_nss, key
    s9 = (root / "selection" / "s9_candidates.py").read_text()
    assert rules.SOURCE_QUERY_HEAD in s9
    assert rules.SOURCE_QUERY_TAIL.replace("{}", "{','.join(ids[k:k + 100])}") in s9


def test_query_texts_hit_the_published_cache(root, out_dir, read_csv):
    """Queries built from the package texts have the names of the cached archive answers."""
    raw = root / "selection" / "raw"

    def cached(tag, query):
        return (raw / f"{tag}_{hashlib.sha256(query.encode()).hexdigest()[:16]}.csv").is_file()

    ids = set()
    for v in ("plan", "elbadry"):
        for r in read_csv(out_dir / f"t3_bound_{v}.csv"):
            ids |= {r["a_id"], r["b_id"]}
    ids = sorted(ids)
    for key, text in rules.NSS_QUERIES.items():
        for k in range(0, len(ids), 100):
            assert cached("s4_" + key, text.format(",".join(ids[k:k + 100]))), key
    listed = read_csv(out_dir / "t4_systems_elbadry_dedup.csv")
    ids = sorted({s for r in listed for s in r["member_ids"].split() + r["rp_extra"].split()})
    for k in range(0, len(ids), 100):
        assert cached("s9_src", rules.SOURCE_QUERY.format(",".join(ids[k:k + 100])))
