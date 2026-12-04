"""Правила отбора попутчика (одна функция на оба варианта).

Вариант "plan" повторяет старый step_b3.py (так получены 245 систем и 253 пары):
  у соседа parallax/parallax_error >= 5 и parallax_error <= 2;
  |plx_A - plx_B| <= b*sqrt(e_A^2 + e_B^2), b = 6 ближе 4", иначе 3;
  dmu <= 0.44*plx_A^1.5*sep^-0.5 + 2*sigma, sigma = корень суммы квадратов ВСЕХ
  четырёх ошибок движения (не по формуле статьи).
Вариант "elbadry" = El-Badry, Rix & Heintz 2021 (arXiv:2101.05282, разд. 2):
  обе звезды: parallax > 1, parallax_over_error > 5, parallax_error < 2, G есть;
  те же b = 3/6 и 0.44*plx^1.5*sep^-0.5;
  sigma_dmu по их ур. 5: ошибка вдоль направления разности движений.
Радиус 10 000 а.е. в обоих вариантах (у статьи 1 пк; план берёт 10 000 а.е.).
pmcoef: множитель к 0.44 (проверка устойчивости, план стр. 2).
Возвращает (прошла?, причина отказа или '', dmu, предел).
"""
import math

# Главный вариант правил с 04.12.2026 (вечер): точные правила статьи. До этого главным был "plan".
MAIN = "elbadry"


def f(x):
    return float(x) if x not in ("", None) else None


def check(a, b, sep, variant="plan", pmcoef=1.0):
    ap, ape, bp, bpe = f(a["parallax"]), f(a["parallax_error"]), f(b["parallax"]), f(b["parallax_error"])
    if bp is None or bpe is None or f(b["pmra"]) is None:
        return False, "у соседа нет параллакса или движения", None, None
    if ap is None or f(a["pmra"]) is None:
        return False, "у главной нет движения", None, None
    if ap <= 1:  # как в шаге 1; важно для обратной проверки, где главной становится сосед
        return False, "у главной параллакс <= 1", None, None
    if variant == "elbadry":
        for x, xe, g in ((ap, ape, a.get("phot_g_mean_mag")), (bp, bpe, b.get("phot_g_mean_mag"))):
            if not (x > 1 and x / xe > 5 and xe < 2 and g not in ("", None)):
                return False, "качество параллакса (обе звезды)", None, None
    else:
        if bp / bpe < 5 or bpe > 2:
            return False, "качество параллакса соседа", None, None
    bb = 6 if sep < 4 else 3
    if abs(ap - bp) > bb * math.hypot(ape, bpe):
        return False, "параллакс не совпадает", None, None
    dra = f(a["pmra"]) - f(b["pmra"]); dde = f(a["pmdec"]) - f(b["pmdec"])
    dmu = math.hypot(dra, dde)
    era2 = f(a["pmra_error"]) ** 2 + f(b["pmra_error"]) ** 2
    ede2 = f(a["pmdec_error"]) ** 2 + f(b["pmdec_error"]) ** 2
    if variant == "elbadry":
        sd = math.sqrt(era2 * dra ** 2 + ede2 * dde ** 2) / dmu if dmu > 0 else math.sqrt(min(era2, ede2))
    else:
        sd = math.sqrt(era2 + ede2)
    lim = pmcoef * 0.44 * ap ** 1.5 * max(sep, 1e-3) ** -0.5 + 2 * sd
    if dmu > lim:
        return False, "движение не совпадает", dmu, lim
    return True, "", dmu, lim
