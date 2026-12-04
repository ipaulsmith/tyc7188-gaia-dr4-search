"""Чтение архива Gaia (TAP, синхронный GET, только чтение).

Каждый ответ архива сохраняется в raw/<метка>_<sha16 запроса>.csv, каждый запрос
пишется в out/queries.jsonl (текст, время UTC, число строк, sha256 ответа).
Повторный запуск берёт ответы из raw/; с флагом окружения NEBO_FRESH=1 (или
после удаления raw/) всё запрашивается заново.
"""
import csv, io, json, os, time, hashlib, datetime, threading, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
_LOCK = threading.Lock()
# не больше 4 запросов к архиву одновременно
THREADS = 4

URL = "https://gea.esac.esa.int/tap-server/tap/sync"
HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")
OUT = os.path.join(HERE, "out")
LOG = os.path.join(OUT, "queries.jsonl")
# Лимиты анонимного доступа: 60 с на синхронный запрос, 50 000 строк
# (https://www.cosmos.esa.int/web/gaia-users/archive/collaborate#GaiaArchiveUserQuotas)
ROW_LIMIT = 50000
FRESH = os.environ.get("NEBO_FRESH") == "1"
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
        except Exception as e:  # сеть, 5xx, ошибка ADQL
            err = e
            time.sleep(5 * (i + 1))
    raise TapError(f"{err}")


def tap(q, tag, expect_cols=None, tries=5):
    """Вернуть список строк (dict). Ответ кешируется по sha256 текста запроса."""
    h = hashlib.sha256(q.encode()).hexdigest()
    fn = os.path.join(RAW, f"{tag}_{h[:16]}.csv")
    if os.path.exists(fn) and not FRESH:
        text = open(fn).read()
        src = "cache"
    else:
        text = _fetch(q, tries)
        if not text.strip() or text.lstrip().startswith("<"):
            raise TapError("ответ не CSV: " + text[:200])
        with open(fn, "w") as f:
            f.write(text)
        src = "archive"
    rows = list(csv.DictReader(io.StringIO(text)))
    if len(rows) >= ROW_LIMIT:
        raise TapError(f"ответ упёрся в лимит {ROW_LIMIT} строк: {fn}")
    if expect_cols:
        hdr = text.splitlines()[0].split(",")
        miss = [c for c in expect_cols if c not in hdr]
        if miss:
            raise TapError(f"нет колонок {miss} в ответе {fn}")
    if src == "cache":  # в журнал только настоящие обращения к архиву, повтор из кэша его не меняет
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
    """jobs: список (query, tag, kwargs). Возвращает список результатов или исключений, в том же порядке."""
    def one(j):
        q, tag, kw = j
        try:
            return tap(q, tag, **kw)
        except Exception as e:
            return e
    with ThreadPoolExecutor(threads) as ex:
        return list(ex.map(one, jobs))
