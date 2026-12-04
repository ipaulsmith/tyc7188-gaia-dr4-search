"""Шаг 5а. Для каждой главной звезды 17 маленьких кругов радиусом 12 500 а.е.:
настоящее место и 16 сдвигов из PREREG.md (0,5° и 1,0°, 8 направлений).
Только звёзды, похожие на главную по параллаксу и движению (фильтр на сервере
шире правил отбора для соседей дальше 0,5″ от центра).

Отличие от PREREG.md: там было «поле 1° скачивается целиком»; такие запросы не
укладываются в 60 с анонимного доступа к архиву, поэтому качаем только сами
сдвинутые круги. Сдвиги, правила и подсчёт те же; изменилась проверка плотности
(см. s5_shift.py)."""
import csv, json, math, os
from gtap import OUT, tap_many, TapError
from s2_neighbours import angsep, COLS

SHIFTS = [(rho, pa) for rho in (0.5, 1.0) for pa in range(0, 360, 45)]
PM_COEF_MAX = 0.63  # = 0.44 * 0.5^-0.5 (фильтр полный для соседей дальше 0,5″); с запасом для ×1.2 дальше 0,7″
R_FACTOR = 12.5     # радиус круга в угл. сек = 12.5 * parallax (12 500 а.е.)


def shifted(ra, dec, rho, pa):
    """сдвиг на rho градусов по позиционному углу pa (по большому кругу)"""
    r0, d0, t, a = map(math.radians, (ra, dec, rho, pa))
    d1 = math.asin(math.sin(d0) * math.cos(t) + math.cos(d0) * math.sin(t) * math.cos(a))
    r1 = r0 + math.atan2(math.sin(a) * math.sin(t) * math.cos(d0), math.cos(t) - math.sin(d0) * math.sin(d1))
    return math.degrees(r1) % 360, math.degrees(d1)


def centres(p):
    ra, de = float(p["ra"]), float(p["dec"])
    return [(ra, de)] + [shifted(ra, de, rho, pa) for rho, pa in SHIFTS]


def cond(p):
    pl, e = float(p["parallax"]), float(p["parallax_error"])
    ea = float(p["pmra_error"]) ** 2 + float(p["pmdec_error"]) ** 2
    return (f"parallax_over_error>5 AND parallax_error<=2 AND ABS(parallax-({pl:.5f}))<6*SQRT(POWER(parallax_error,2)+{e * e:.3g}) "
            f"AND SQRT(POWER(pmra-({float(p['pmra']):.4f}),2)+POWER(pmdec-({float(p['pmdec']):.4f}),2))<"
            f"{PM_COEF_MAX * pl ** 1.5:.4f}+2*SQRT(POWER(pmra_error,2)+POWER(pmdec_error,2)+{ea:.3g})")


def clause(p):
    r = R_FACTOR * float(p["parallax"]) / 3600
    cs = " OR ".join(f"1=CONTAINS(POINT(ra,dec),CIRCLE({a:.6f},{d:.6f},{r:.6f}))" for a, d in centres(p))
    return f"(({cs}) AND {cond(p)})"


if __name__ == "__main__":
    P = list(csv.DictReader(open(os.path.join(OUT, "t1_primaries.csv"))))
    pending = [P[i:i + 4] for i in range(0, len(P), 4)]
    found, errors = {}, {}
    while pending:
        res = tap_many([(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE " + " OR ".join(clause(p) for p in g),
                         "s5_cones", dict(expect_cols=["source_id"], tries=2)) for g in pending])
        nxt = []
        for g, rows in zip(pending, res):
            if isinstance(rows, Exception):
                if len(g) > 1:
                    nxt += [g[:len(g) // 2], g[len(g) // 2:]]
                else:
                    errors[g[0]["source_id"]] = str(rows)[:300]
                continue
            for p in g:
                r = R_FACTOR * float(p["parallax"])
                cs = centres(p)
                found[p["source_id"]] = [(k, row) for row in rows for k, (a, d) in enumerate(cs)
                                         if angsep(a, d, float(row["ra"]), float(row["dec"])) <= r]
        print(f"готово {len(found)}/{len(P)}, на повтор {len(nxt)} пачек, ошибок {len(errors)}", flush=True)
        pending = nxt
    with open(os.path.join(OUT, "t5_cones.csv"), "w") as f:
        w = None
        for pid in sorted(found):
            for k, g in sorted(found[pid], key=lambda t: (t[0], t[1]["source_id"])):
                row = dict(a_id=pid, cone=k, **{"b_" + c: v for c, v in g.items()})
                if w is None:
                    w = csv.DictWriter(f, fieldnames=list(row.keys())); w.writeheader()
                w.writerow(row)
    summ = dict(primaries=len(P), answered=len(found), failed=len(errors), errors=errors,
                rows=sum(len(v) for v in found.values()))
    json.dump(summ, open(os.path.join(OUT, "s5_fields_summary.json"), "w"), ensure_ascii=False, indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k != "errors"}, ensure_ascii=False))
