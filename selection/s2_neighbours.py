"""Шаг 2. Все источники Gaia DR4 в круге 10 000 а.е. вокруг каждой главной звезды.

Радиус круга в угл. сек = 10 * parallax(мсд) (10 000 а.е. на расстоянии 1000/parallax пк).
Берём ВСЕ источники в круге, без фильтра по параллаксу: отбор делает шаг 3.
Проверка полноты: для каждой пачки кругов отдельный COUNT(*) с тем же условием;
число строк должно совпасть. Пачка, которая не прошла (таймаут 60 с), делится пополам.

Можно запускать и для сдвинутых центров (шаг 5): run_cones(centres, tag).
"""
import csv, json, math, os, sys
from gtap import tap_many, OUT, TapError

COLS = ("source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, "
        "phot_g_mean_mag, bp_rp, ruwe, radial_velocity, radial_velocity_error")


def angsep(ra1, de1, ra2, de2):
    """угловое расстояние, угл. сек (гаверсинус)"""
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    a = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2) ** 2
    return math.degrees(2 * math.asin(min(1.0, math.sqrt(a)))) * 3600


def _cond(c):
    s = "1=CONTAINS(POINT(ra,dec),CIRCLE(%.9f,%.9f,%.9f))" % (c["ra"], c["dec"], c["radius"] / 3600)
    return f"({s} AND {c['cond']})" if c.get("cond") else s


def _queries(cs, tag, extra, count=True):
    where = "(" + " OR ".join(_cond(c) for c in cs) + ")" + extra
    if not count:  # без контрольного COUNT (полнота: нет ошибки и меньше 50 000 строк)
        return [None, (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE {where}", tag, dict(expect_cols=["source_id"], tries=2))]
    return [(f"SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE {where}", tag + "_count", dict(tries=2)),
            (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE {where}", tag, dict(expect_cols=["source_id"], tries=2))]


def run_cones(centres, tag, batch=20, extra="", count=True):
    """centres: список dict(id, ra, dec, radius[arcsec]). Возвращает
    ({id: [строки в круге с полем sep]}, {id: ошибка}). Пачки идут в 4 потока;
    пачка с ошибкой или неполным ответом делится пополам, одиночный круг с ошибкой
    записывается в ошибки."""
    found, errors = {}, {}
    pending = [centres[i:i + batch] for i in range(0, len(centres), batch)]
    while pending:
        jobs = [q for cs in pending for q in _queries(cs, tag, extra, count)]
        got = iter(tap_many([j for j in jobs if j is not None]))
        res = [next(got) if j is not None else None for j in jobs]
        nxt = []
        for k, cs in enumerate(pending):
            cnt, rows = res[2 * k], res[2 * k + 1]
            err = cnt if isinstance(cnt, Exception) else rows if isinstance(rows, Exception) else None
            if err is None and cnt is not None and len(rows) != int(cnt[0]["n"]):
                err = TapError(f"неполный ответ: {len(rows)} строк из {cnt[0]['n']}")
            if err is not None:
                if len(cs) > 1:
                    h = len(cs) // 2; nxt += [cs[:h], cs[h:]]
                else:
                    errors[cs[0]["id"]] = str(err)[:300]
                continue
            for c in cs:
                found[c["id"]] = [dict(g, sep=s) for g in rows
                                  for s in [angsep(c["ra"], c["dec"], float(g["ra"]), float(g["dec"]))]
                                  if s <= c["radius"]]
        print(f"{tag}: готово {len(found)}/{len(centres)} кругов, на повтор {len(nxt)} пачек, ошибок {len(errors)}", flush=True)
        pending = nxt
    return found, errors


if __name__ == "__main__":
    P = list(csv.DictReader(open(os.path.join(OUT, "t1_primaries.csv"))))
    cen = [dict(id=p["source_id"], ra=float(p["ra"]), dec=float(p["dec"]), radius=10 * float(p["parallax"]))
           for p in P]
    found, errors = run_cones(cen, "s2_cone")
    with open(os.path.join(OUT, "t2_cone_sources.csv"), "w") as f:
        w = None
        for pid in sorted(found):
            for g in sorted(found[pid], key=lambda g: g["source_id"]):
                if g["source_id"] == pid:
                    continue
                row = dict(a_id=pid, **{("b_" + k if k != "sep" else "sep"): v for k, v in g.items()})
                if w is None:
                    w = csv.DictWriter(f, fieldnames=list(row.keys())); w.writeheader()
                w.writerow(row)
    self_found = sum(1 for pid in found if any(g["source_id"] == pid for g in found[pid]))
    summ = dict(primaries=len(P), cones_answered=len(found), cones_failed=len(errors), errors=errors,
                primary_found_in_own_cone=self_found,
                cones_with_other_sources=sum(1 for pid in found if any(g["source_id"] != pid for g in found[pid])),
                other_sources_total=sum(sum(1 for g in v if g["source_id"] != pid) for pid, v in found.items()))
    json.dump(summ, open(os.path.join(OUT, "s2_summary.json"), "w"), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k != "errors"}, ensure_ascii=False))
