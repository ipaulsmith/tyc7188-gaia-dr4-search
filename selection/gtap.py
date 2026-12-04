"""Reader of the Gaia archive (TAP, synchronous GET requests, read only).

Question: what does the Gaia archive answer to this ADQL query?

Every answer of the archive is saved as raw/<tag>_<first 16 hex digits of the sha256
of the query text>.csv. Every real request is written to out/queries.jsonl (query text,
UTC time, number of rows, sha256 of the answer). A second run reads the answers from
raw/ and sends nothing. With the environment variable GAIA_FRESH=1 (or after raw/ is
deleted) everything is asked again.

Inputs: an ADQL query and a short tag for the file name.
Outputs: rows as a list of dicts; files in raw/; lines in out/queries.jsonl.
The other scripts import this module; it is not run on its own.
"""
import csv, io, json, os, time, hashlib, datetime, threading, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
_LOCK = threading.Lock()
# at most 4 requests to the archive at the same time
THREADS = 4

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
OUT = os.path.join(HERE, "out")
LOG = os.path.join(OUT, "queries.jsonl")
# Limits of anonymous access: 60 s per synchronous request, 50 000 rows
# (https://www.cosmos.esa.int/web/gaia-users/archive/collaborate#GaiaArchiveUserQuotas)
ROW_LIMIT = 50000
FRESH = os.environ.get("GAIA_FRESH") == "1"
os.makedirs(RAW, exist_ok=True); os.makedirs(OUT, exist_ok=True)


class TapError(RuntimeError):
    pass


def _fetch(q, tries=5):
    url = URL + "?" + urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    err = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
            return urllib.request.urlopen(req, timeout=600).read().decode()
        except Exception as e:  # network, 5xx, ADQL error
            err = e
            time.sleep(5 * (i + 1))
    raise TapError(f"{err}")


def tap(q, tag, expect_cols=None, tries=5):
    """Return a list of rows (dicts). The answer is cached by the sha256 of the query text."""
    h = hashlib.sha256(q.encode()).hexdigest()
    fn = os.path.join(RAW, f"{tag}_{h[:16]}.csv")
    if os.path.exists(fn) and not FRESH:
        text = open(fn).read()
        src = "cache"
    else:
        text = _fetch(q, tries)
        if not text.strip() or text.lstrip().startswith("<"):
            raise TapError("answer is not CSV: " + text[:200])
        with open(fn, "w") as f:
            f.write(text)
        src = "archive"
    rows = list(csv.DictReader(io.StringIO(text)))
    if len(rows) >= ROW_LIMIT:
        raise TapError(f"answer hit the limit of {ROW_LIMIT} rows: {fn}")
    if expect_cols:
        hdr = text.splitlines()[0].split(",")
        miss = [c for c in expect_cols if c not in hdr]
        if miss:
            raise TapError(f"columns {miss} missing in answer {fn}")
    if src == "cache":  # only real requests to the archive go to the log; a re-run from the cache does not change it
        return rows
    with _LOCK, open(LOG, "a") as f:
        f.write(json.dumps(dict(
            utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
            tag=tag, src=src, rows=len(rows), file=os.path.relpath(fn, HERE),
            sha256=hashlib.sha256(text.encode()).hexdigest(), query=q), ensure_ascii=False) + "\n")
    return rows


def fnum(x):
    return float(x) if x not in ("", None) else None


def tap_many(jobs, threads=THREADS):
    """jobs: list of (query, tag, kwargs). Returns a list of results or exceptions, in the same order."""
    def one(j):
        q, tag, kw = j
        try:
            return tap(q, tag, **kw)
        except Exception as e:
            return e
    with ThreadPoolExecutor(threads) as ex:
        return list(ex.map(one, jobs))
