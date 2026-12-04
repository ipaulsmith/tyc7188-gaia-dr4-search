# Проверки орбит по лучевым скоростям Gaia DR4.
#  A: 23 прохода с двумя наборами линий + 11 со смешанной линией; ищем внешнюю орбиту ~505 сут.
#  C: 43 одиночные скорости (свет D в окне спектрографа); орбита 477 сут.
#  1. Прогноз по положениям без подгонки: какую кривую скоростей даёт орбита Gaia, если линии весят как свет.
#  2. Ложные тревоги поиска периода только по скоростям (одна сетка для данных и имитаций, 4 модели шума).
#  3. Устойчивость амплитуды K: выборки линий, шум, метки, выкидывание кусков.
#  4. Отложенные замеры: K по части данных, предсказание остальных.
# Запуск: из orbits_extra/: python scripts/e2_rv.py > out/e2_rv.txt
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2dist
from common import *

RNG = np.random.default_rng(4415)
NSIM = 4000
KMS = 4.740470446


def k_phot(orb):
    """K центра света по положениям, если линии весят как свет в полосе G: 2π a0/plx sin i / (P sqrt(1-e²))."""
    a1 = orb['a0'] / orb['plx']
    return 2 * np.pi * a1 * np.sin(np.radians(orb['inc'])) / (orb['P'] / 365.25 * np.sqrt(1 - orb['e'] ** 2)) * KMS


# ---------------------------------------------------------------- данные A
RA = load_rv_A()
td, ts = RA['td'], RA['ts']
nd, ns = len(td), len(ts)
fin_d = rv_f(td, SB2_A['P'], SB2_A['e'], SB2_A['tp'], SB2_A['w'])
fin_s = rv_f(ts, SB2_A['P'], SB2_A['e'], SB2_A['tp'], SB2_A['w'])
# метки линий: по внутренней орбите Gaia (без всякой внешней орбиты)
p1 = SB2_A['g'] + SB2_A['K1'] * fin_d; p2 = SB2_A['g'] - SB2_A['K2'] * fin_d
SWAP = (np.abs(RA['vb'] - p1) + np.abs(RA['va'] - p2)) < (np.abs(RA['va'] - p1) + np.abs(RA['vb'] - p2))
V1 = np.where(SWAP, RA['vb'], RA['va']); E1 = np.where(SWAP, RA['eb'], RA['ea'])
V2 = np.where(SWAP, RA['va'], RA['vb']); E2 = np.where(SWAP, RA['ea'], RA['eb'])


def A_design(fo_d, fo_s, use=('d', 's')):
    """Столбцы: g, K1, K2, c, затем внешняя орбита (fo_*: (n, m))."""
    m = fo_d.shape[1] if fo_d is not None else 0
    blocks, y, e, kind, tt = [], [], [], [], []
    z = np.zeros
    if 'd' in use:
        blocks.append(np.c_[np.ones(nd), fin_d, z(nd), z(nd)] if m == 0 else np.c_[np.ones(nd), fin_d, z(nd), z(nd), fo_d])
        blocks.append(np.c_[np.ones(nd), z(nd), -fin_d, z(nd)] if m == 0 else np.c_[np.ones(nd), z(nd), -fin_d, z(nd), fo_d])
        y += [V1, V2]; e += [E1, E2]; kind += [np.zeros(nd), np.zeros(nd)]; tt += [td, td]
    if 's' in use:
        blocks.append(np.c_[np.ones(ns), z(ns), z(ns), fin_s] if m == 0 else np.c_[np.ones(ns), z(ns), z(ns), fin_s, fo_s])
        y.append(RA['vs']); e.append(RA['es']); kind.append(np.ones(ns)); tt.append(ts)
    M = np.vstack(blocks); keep = np.abs(M).sum(0) > 0
    return M[:, keep], np.concatenate(y), np.concatenate(e), np.concatenate(kind).astype(int), np.concatenate(tt)


def ml_jitter(M, y, e, kind, jmin=(0.0, 0.0)):
    def nll(x):
        j = np.abs(x) + np.array(jmin); s = np.sqrt(e ** 2 + j[kind] ** 2)
        _, _, c2, _ = wls(M, y, s); return 0.5 * c2 + np.log(s).sum()
    r = minimize(nll, [2.0, 1.0], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-5))
    j = np.abs(r.x) + np.array(jmin)
    return j, r.fun


def profile_K(Mb, fo, y, e, kind, jmin=(0.0, 0.0)):
    """K по профилю правдоподобия: при каждом K заново подбираются шумы групп и остальные параметры.
    Возвращает K, интервал 68 % (спад lnL на 0,5), шумы, 2ΔlnL против модели без внешней орбиты."""
    M = np.c_[Mb, fo]
    j1, nll1 = ml_jitter(M, y, e, kind, jmin)
    s = np.sqrt(e ** 2 + j1[kind] ** 2); p, *_ = wls(M, y, s); K0 = p[-1]
    _, nll0 = ml_jitter(Mb, y, e, kind, jmin)
    def prof(K): return ml_jitter(Mb, y - K * fo, e, kind, jmin)[1]
    grid = K0 + np.linspace(-6, 6, 121)
    L = np.array([prof(K) for K in grid]); Lmin = min(L.min(), nll1)
    ok = grid[L - Lmin <= 0.5]
    lo, hi = (ok.min(), ok.max()) if len(ok) else (np.nan, np.nan)
    return K0, (lo, hi), j1, 2 * (nll0 - nll1)


def fo_shape(t, orb):
    return rv_f(t, orb['P'], orb['e'], orb['tp'], orb['w'])[:, None]


print('=' * 100)
print('A. Скорости пары Aa1+Aa2')
print(f'  замеров: двух линий {nd} (две скорости каждый), смешанной линии {ns}; охват {np.ptp(np.r_[td, ts]):.0f} сут')
print(f'  метки линий по внутренней орбите Gaia (без внешней): переставлено {SWAP.sum()} из {nd} относительно опубликованного порядка; '
      f'флаг Gaia is_reordered стоит у {RA["reord"].sum()}; совпадение моих перестановок с флагом: {(SWAP == RA["reord"]).sum()} из {nd}')

print()
print('1. Прогноз по положениям без подгонки скоростей')
KA = k_phot(ORB_A_OUT)
print(f'  K центра света пары по орбите Gaia (a0 {ORB_A_OUT["a0"]:.3f} мсд, наклон {ORB_A_OUT["inc"]:.1f}°) = {KA:.2f} км/с, '
      'если линии весят как свет в полосе G (тогда K не зависит от масс).')
M0, y0, e0, k0, t0 = A_design(None, None)
jA, _ = ml_jitter(M0, y0, e0, k0)
sA = np.sqrt(e0 ** 2 + jA[k0] ** 2)
_, _, c2_0, _ = wls(M0, y0, sA)
for sgn in (+1, -1):
    fo = fo_shape(t0, ORB_A_OUT)[:, 0] * KA * sgn
    _, _, c2s, _ = wls(M0, y0 - fo, sA)
    print(f'  знак {"+" if sgn > 0 else "-"}: хи-квадрат {c2s:.1f} против {c2_0:.1f} без внешней орбиты (шум по правдоподобию без внешней орбиты: '
          f'линии пар {jA[0]:.2f}, смешанная {jA[1]:.2f} км/с)')
Mk = np.c_[M0, fo_shape(t0, ORB_A_OUT)]
pk, ck, c2k, _ = wls(Mk, y0, sA)
print(f'  K свободно при той же форме: {pk[-1]:+.2f} ± {np.sqrt(ck[-1, -1]):.2f} км/с, хи-квадрат {c2k:.1f}')

print()
print('2. Ложные тревоги: поиск внешнего периода только по скоростям A')
SPAN_A = np.ptp(np.r_[td, ts])
PS = period_grid(30, 2500, SPAN_A, 5)
TR = trial_list(PS, es=(0.0, 0.2, 0.4, 0.6), ntp=12)
print(f'  сетка {len(PS)} периодов 30-2500 сут, e 0/0,2/0,4/0,6, 12 моментов периастра: {len(TR)} пробных орбит; ω свободна (два линейных столбца)')


def A_trial_cols(P, e, tp):
    return np.r_[rv_cols(td, P, e, tp), rv_cols(td, P, e, tp), rv_cols(ts, P, e, tp)]


scA = Scanner(M0 / sA[:, None], lambda P, e, tp: A_trial_cols(P, e, tp) / sA[:, None], TR)
gA, cbA = scA.gains(y0 / sA)


def peaks_of(g, TRl, n=5, sep=0.06):
    best = {}
    for k, tr in enumerate(TRl): best[tr[0]] = max(best.get(tr[0], 0), g[k])
    Ps = np.array(sorted(best)); G = np.array([best[p] for p in Ps]); out = []
    for k in np.argsort(-G):
        if all(abs(np.log(Ps[k] / q)) > sep for q, _ in out): out.append((Ps[k], G[k]))
        if len(out) == n: break
    return out


pkA = peaks_of(gA, TR)
print('  лучшие периоды: ' + '; '.join(f'{P:.1f} сут ({G:.1f})' for P, G in pkA))
# остатки модели с внешней орбитой формы Gaia -> шум без сигнала
resA = (y0 - Mk @ pk) / sA
grp1 = groups_by_gap(t0, 1.0); grp7 = groups_by_gap(t0, 7.0)


def sim_table(sc, Mnull, sig, res_w, g1, g7, g_real, c2b_real, label):
    R_real = g_real.max() / c2b_real
    print(f'  {label}: настоящие данные R = {R_real:.3f} (выигрыш {g_real.max():.1f} из {c2b_real:.1f})')
    out = {}
    for mode in ('g', 'p', 's1', 's7'):
        if mode == 'g': Y = RNG.normal(size=(len(sig), NSIM))
        elif mode == 'p': Y = np.stack([RNG.permutation(res_w) for _ in range(NSIM)], 1)
        else:
            gg = g1 if mode == 's1' else g7
            Y = res_w[:, None] * RNG.choice([-1.0, 1.0], size=(gg.max() + 1, NSIM))[gg]
        R, Gm = [], []
        for a in range(0, NSIM, 250):
            G, C2 = sc.gains(Y[:, a:a + 250]); Gm.append(G.max(0)); R.append(G.max(0) / C2)
        R, Gm = np.concatenate(R), np.concatenate(Gm)
        n_ex = int((R >= R_real).sum())
        txt = f'{n_ex} из {NSIM}' + (f' (верхняя граница 95 %: {300 / NSIM:.3f} %)' if n_ex == 0 else f' ({100 * n_ex / NSIM:.2f} %)')
        print(f'     {mode:3s}: R медиана {np.median(R):.3f}, 99-й процентиль {np.percentile(R, 99):.3f}, максимум {R.max():.3f}; не меньше настоящего: {txt}')
        out[mode] = (R, Gm)
    return out


simA = sim_table(scA, M0, sA, resA, grp1, grp7, gA, cbA, 'A, весь поиск')
# пик именно около 505 сут: насколько часто шум даёт такой выигрыш где угодно
k505 = [k for k, tr in enumerate(TR) if 470 < tr[0] < 545]
print(f'  выигрыш в окне 470-545 сут: {gA[k505].max():.1f}; сильнейший вне окна: {np.max(np.delete(gA, k505)):.1f}')

print()
print('3. Устойчивость K внешней орбиты A (форма и фаза из положений Gaia, знак свободен)')


def K_variant(use=('d', 's'), jmin=(0.0, 0.0), mask_d=None, mask_s=None, single_extraction=False, labels='model'):
    global V1, V2, E1, E2
    sv = (V1, V2, E1, E2)
    if labels == 'gaia':
        V1, V2, E1, E2 = RA['va'], RA['vb'], RA['ea'], RA['eb']
    try:
        if single_extraction:
            # скорости, извлечённые как для одной звезды: 23 из таблицы пар + 11 смешанных
            t = np.r_[td, ts]; y = np.r_[RA['vsd'], RA['vs']]; e = np.r_[RA['esd'], RA['es']]
            fi = np.r_[fin_d, fin_s]; M = np.c_[np.ones(len(t)), fi, fo_shape(t, ORB_A_OUT)]
            kind = np.zeros(len(t), int)
        else:
            M, y, e, kind, t = A_design(fo_shape(td, ORB_A_OUT), fo_shape(ts, ORB_A_OUT), use)
        keep = np.ones(len(y), bool)
        if mask_d is not None and not single_extraction and 'd' in use:
            keep[:2 * nd] = np.r_[mask_d, mask_d]
        if mask_s is not None and not single_extraction and 's' in use:
            keep[-ns:] = mask_s
        M, y, e, kind = M[keep], y[keep], e[keep], kind[keep]
        M = M[:, np.abs(M).sum(0) > 0]
        return profile_K(M[:, :-1], M[:, -1], y, e, kind, jmin) + (keep.sum(),)
    finally:
        V1, V2, E1, E2 = sv


rows = [('все 34 прохода (57 скоростей), метки по внутренней орбите', {}),
        ('метки как опубликовала Gaia (без перестановок)', dict(labels='gaia')),
        ('только 23 прохода с двумя линиями', dict(use=('d',))),
        ('только 11 смешанных линий', dict(use=('s',))),
        ('шум смешанной линии не меньше 1 км/с', dict(jmin=(0.0, 1.0))),
        ('шум обеих групп не меньше 1 км/с', dict(jmin=(1.0, 1.0))),
        ('34 скорости, извлечённые как для одной звезды', dict(single_extraction=True))]
order_all = np.argsort(np.r_[td, ts]); tall = np.r_[td, ts]
edges = np.quantile(tall, np.linspace(0, 1, 7))
for b in range(6):
    lo, hi = edges[b], edges[b + 1] + (1e-6 if b == 5 else 0)
    md = ~((td >= lo) & (td < hi)); ms = ~((ts >= lo) & (ts < hi))
    rows.append((f'без куска {b + 1} из 6 по времени', dict(mask_d=md, mask_s=ms)))
# без самого точного смешанного замера
ms = np.ones(ns, bool); ms[np.argmin(RA['es'])] = False
rows.append((f'без самого точного смешанного замера (ошибка {RA["es"].min():.2f})', dict(mask_s=ms)))
print('  K и интервал 68 % по профилю правдоподобия (шумы групп подбираются заново при каждом K); 2ΔlnL против модели без внешней орбиты')
for lab, kw in rows:
    K, (lo, hi), j, d2, n = K_variant(**kw)
    print(f'  {lab:58s} скоростей {n:2d}: K {K:+.2f} км/с [{lo:+.2f} .. {hi:+.2f}]; шум {j[0]:.2f}/{j[1]:.2f}; 2ΔlnL {d2:.1f}')

print()
print('4. Отложенные замеры A: K и γ по части, предсказание остальных (форма из положений)')


def holdout_A(test_mask_t):
    M, y, e, kind, t = A_design(fo_shape(td, ORB_A_OUT), fo_shape(ts, ORB_A_OUT))
    te = test_mask_t(t); tr = ~te
    j, _ = ml_jitter(M[tr], y[tr], e[tr], kind[tr]); s = np.sqrt(e ** 2 + j[kind] ** 2)
    out = []
    for withK in (False, True):
        Mm = M if withK else M[:, :-1]
        p, *_ = wls(Mm[tr], y[tr], s[tr]); r = y[te] - Mm[te] @ p
        out.append((np.sqrt(np.mean(r ** 2)), ((r / s[te]) ** 2).sum()))
    return out, te.sum()


for b in range(5):
    q = np.quantile(tall, [b / 5, (b + 1) / 5])
    (r0, r1), n = holdout_A(lambda t: (t >= q[0]) & (t <= q[1]))
    print(f'  кусок {b + 1} из 5 (отложено {n} скоростей): средний квадрат ошибки без внешней орбиты {r0[0]:.2f} км/с (хи-квадрат {r0[1]:.1f}), '
          f'с внешней {r1[0]:.2f} ({r1[1]:.1f})')

# ---------------------------------------------------------------- C
print()
print('=' * 100)
print('C. Скорости C (окно спектрографа включает D)')
tc, vc, ec, rowsC = load_rv_C()
bit56 = np.array([(int(r['radial_velocity_status']) >> 56) & 1 for r in rowsC]).astype(bool)
print(f'  скоростей {len(tc)}; из них с битом 56 в radial_velocity_status (отметка разделения соседнего спектра) {bit56.sum()}')
KC = k_phot(ORB_C)
print(f'  K центра света C по положениям (a0 {ORB_C["a0"]:.3f} мсд, наклон {ORB_C["inc"]:.1f}°): {KC:.2f} ± '
      f'{KC * np.hypot(ORB_C["a0_err"] / ORB_C["a0"], ORB_C["plx_err"] / ORB_C["plx"]):.2f} км/с')
fC = fo_shape(tc, ORB_C)[:, 0]


def C_fit(mask=None, jmin=0.0, extra=None):
    m = np.ones(len(tc), bool) if mask is None else mask
    M = np.c_[np.ones(m.sum()), fC[m]]
    if extra is not None: M = np.c_[M, extra[m]]
    kind = np.zeros(m.sum(), int)
    K0, (lo, hi), j, d2 = profile_K(np.delete(M, 1, axis=1), M[:, 1], vc[m], ec[m], kind, (jmin, 0.0))
    s = np.sqrt(ec[m] ** 2 + j[0] ** 2); p, *_ = wls(M, vc[m], s)
    return K0, (lo, hi), j[0], d2, p[0]


print()
print('1. Прогноз по положениям без подгонки')
M0c = np.ones((len(tc), 1)); jc, _ = ml_jitter(M0c, vc, ec, np.zeros(len(tc), int))
sc_ = np.sqrt(ec ** 2 + jc[0] ** 2)
_, _, c2c0, _ = wls(M0c, vc, sc_)
for sgn in (+1, -1):
    _, _, c2s, _ = wls(M0c, vc - sgn * KC * fC, sc_)
    print(f'  знак {"+" if sgn > 0 else "-"}, K = {KC:.2f} без подгонки: хи-квадрат {c2s:.1f} против {c2c0:.1f} у постоянной скорости (шум {jc[0]:.2f} км/с)')
K, (lo, hi), j, d2, g0 = C_fit()
print(f'  K свободно: {K:+.2f} км/с, 68 % [{lo:+.2f} .. {hi:+.2f}] (шум {j:.2f}), 2ΔlnL {d2:.1f}; отношение |K|/K_полож = {abs(K) / KC:.2f} '
      f'[{min(abs(lo), abs(hi)) / KC:.2f} .. {max(abs(lo), abs(hi)) / KC:.2f}]')

print()
print('2. Ложные тревоги: поиск периода только по скоростям C')
SPAN_C = np.ptp(tc)
PSc = period_grid(30, 2500, SPAN_C, 5); TRc = trial_list(PSc, ntp=12)
scC = Scanner(M0c / sc_[:, None], lambda P, e, tp: rv_cols(tc, P, e, tp) / sc_[:, None], TRc)
gC, cbC = scC.gains(vc / sc_)
print(f'  сетка {len(PSc)} периодов, {len(TRc)} пробных орбит; лучшие: ' + '; '.join(f'{P:.1f} сут ({G:.1f})' for P, G in peaks_of(gC, TRc)))
pC, cC, _, _ = wls(np.c_[M0c, fC], vc, sc_)
resC = (vc - np.c_[M0c, fC] @ pC) / sc_
simC = sim_table(scC, M0c, sc_, resC, groups_by_gap(tc, 1.0), groups_by_gap(tc, 7.0), gC, cbC, 'C, весь поиск')
k477 = [k for k, tr in enumerate(TRc) if 440 < tr[0] < 520]
print(f'  выигрыш в окне 440-520 сут {gC[k477].max():.1f}; ')
# пик 85 сут после вычитания орбиты 477
scR = Scanner(np.c_[M0c, fC] / sc_[:, None], lambda P, e, tp: rv_cols(tc, P, e, tp) / sc_[:, None], TRc)
gR, cbR = scR.gains(vc / sc_)
k85 = [k for k, tr in enumerate(TRc) if 80 < tr[0] < 90]
print(f'  после вычитания орбиты 477 сут: сильнейшие остаточные периоды ' + '; '.join(f'{P:.1f} ({G:.1f})' for P, G in peaks_of(gR, TRc, 3))
      + f'; в окне 80-90 сут {gR[k85].max():.1f}')
simR = sim_table(scR, np.c_[M0c, fC], sc_, resC, groups_by_gap(tc, 1.0), groups_by_gap(tc, 7.0), gR, cbR, 'C, остаток после 477 сут')

print()
print('3. Устойчивость K у C (форма и фаза из положений)')
rowsK = [('все 43', None, 0.0), (f'без {bit56.sum()} с битом 56', ~bit56, 0.0), ('шум не меньше 2 км/с', None, 2.0)]
eC = np.quantile(tc, np.linspace(0, 1, 7))
for b in range(6):
    rowsK.append((f'без куска {b + 1} из 6 по времени', ~((tc >= eC[b]) & (tc <= eC[b + 1])), 0.0))
Ks = []
for lab, m, jm in rowsK:
    K, (lo, hi), j, d2, g0 = C_fit(m, jm)
    Ks.append(abs(K))
    print(f'  {lab:28s}: K {K:+.2f} км/с [{lo:+.2f} .. {hi:+.2f}], шум {j:.2f}, 2ΔlnL {d2:.1f}, γ {g0:.2f}')
# выкидывание по одной
jk = [abs(C_fit(np.arange(len(tc)) != i)[0]) for i in range(len(tc))]
print(f'  выкидывание по одной скорости: K от {min(jk):.2f} до {max(jk):.2f} км/с')

print()
print('4. Отложенные замеры C: K по 4/5, предсказание 1/5')
tot0, tot1, totP = [], [], []
for b in range(5):
    q = np.quantile(tc, [b / 5, (b + 1) / 5]); te = (tc >= q[0]) & (tc <= q[1]); tr = ~te
    M = np.c_[np.ones(len(tc)), fC]
    j, _ = ml_jitter(M[tr], vc[tr], ec[tr], np.zeros(tr.sum(), int)); s = np.sqrt(ec ** 2 + j[0] ** 2)
    p0, *_ = wls(M[tr, :1], vc[tr], s[tr]); p1, *_ = wls(M[tr], vc[tr], s[tr])
    r0 = vc[te] - M[te, :1] @ p0; r1 = vc[te] - M[te] @ p1
    # без подгонки K: только знак из обучающей части, K из положений
    sg = np.sign(p1[1]); pz, *_ = wls(M[tr, :1], vc[tr] - sg * KC * fC[tr], s[tr]); rz = vc[te] - pz[0] - sg * KC * fC[te]
    tot0 += list(r0); tot1 += list(r1); totP += list(rz)
    print(f'  кусок {b + 1} (отложено {te.sum()}): без орбиты {np.sqrt(np.mean(r0 ** 2)):.2f} км/с; K по части {np.sqrt(np.mean(r1 ** 2)):.2f}; '
          f'K из положений {np.sqrt(np.mean(rz ** 2)):.2f}')
print(f'  всего: без орбиты {np.sqrt(np.mean(np.square(tot0))):.2f}; K по части {np.sqrt(np.mean(np.square(tot1))):.2f}; '
      f'K из положений {np.sqrt(np.mean(np.square(totP))):.2f} км/с')
