# Проверки орбит по отдельным положениям Gaia DR4.
#  1. Пересчёт орбит C (477 сут), A (505 сут) и контроль D.
#  2. Ложные тревоги: поиск периода по той же сетке в данных без длинной орбиты, 4 модели шума.
#  3. Устойчивость: выкидывание кусков по времени и по углу скана, другой шум, другие члены модели.
#  4. Отложенные замеры: подгонка по части, предсказание остальных (C, A, контроль D).
# Запуск: из orbits_extra/: python scripts/e1_astrometry.py > out/e1_astrometry.txt
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2dist
from common import *

RNG = np.random.default_rng(20261204)
NSIM = 4000
PA_CD = 95.13                                   # направление C -> D на небе, градусы

C = load_ast(f'{BASE}/check2/data/ast_C.csv'); D = load_ast(f'{BASE}/check2/data/ast_D.csv'); A = load_ast(f'{BASE}/check2/data/ast_A.csv')
STAR = dict(C=dict(D=C, acc=True, inner=None, orb=ORB_C),
            D=dict(D=D, acc=True, inner=None, orb=ORB_C),          # у D проверяем орбиту C
            A=dict(D=A, acc=False, inner=ORB_A_IN, orb=ORB_A_OUT))
SPAN = np.ptp(C['T'])
PS = period_grid(30, 2500, SPAN, 5)
TRIALS = trial_list(PS)


def model(s, idx, orb=None):
    M = base_cols(s['D'], idx, acc=s['acc'], inner=s['inner'])
    if orb is not None: M = np.c_[M, orbit_cols(s['D'], idx, orb['P'], orb['e'], orb['tp'])]
    return M


def refine(s, idx, sig, P0, e0, tp0):
    D = s['D']; B = base_cols(D, idx, acc=s['acc'], inner=s['inner'])
    def f(x):
        P, e, tp = x
        if not (0 <= e < 0.95 and 20 < P < 5000): return 1e12
        M = np.c_[B, orbit_cols(D, idx, P, e, tp)]
        return wls(M, D['W'][idx], sig)[2]
    best = None
    for e_start in (max(e0, 0.05), 0.3):
        r = minimize(f, [P0, e_start, tp0], method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4, maxiter=4000))
        if best is None or r.fun < best.fun: best = r
    P, e, tp = best.x
    M = np.c_[B, orbit_cols(D, idx, P, e, tp)]
    p, cov, c2, _ = wls(M, D['W'][idx], sig)
    return dict(P=P, e=e, tp=tp, c2=c2, p=p, cov=cov, nb=B.shape[1])


def a0_err(p, cov, sl, n=3000):
    d = np.random.default_rng(1).multivariate_normal(p, cov, n)
    return np.std([a0_from_ABFG(*x[sl]) for x in d])


def scan(s, idx, sig):
    D = s['D']
    B = base_cols(D, idx, acc=s['acc'], inner=s['inner']) / sig[:, None]
    return Scanner(B, lambda P, e, tp: orbit_cols(D, idx, P, e, tp) / sig[:, None], TRIALS)


def top_peaks(g, n=4, sep=0.08):
    Pbest = np.array([TRIALS[k][0] for k in range(len(TRIALS))])
    gp = {}
    for k in range(len(TRIALS)):
        P = Pbest[k]; gp[P] = max(gp.get(P, 0), g[k])
    Ps = np.array(sorted(gp)); G = np.array([gp[P] for P in Ps])
    out = []
    for k in np.argsort(-G):
        if all(abs(np.log(Ps[k] / q)) > sep for q, _ in out): out.append((Ps[k], G[k]))
        if len(out) == n: break
    return out, Ps, G


print('=' * 100)
print('1. Пересчёт орбит по отдельным положениям (один замер на проход, ПЗС AF1-AF9 с used_by_agis_al)')
FIT = {}
for nm in 'CAD':
    s = STAR[nm]; Dd = s['D']; idx = np.arange(len(Dd['W'])); o = s['orb']
    M = model(s, idx, o)
    j = jitter_for(M, Dd['W'][idx], Dd['E'][idx])
    sig = np.sqrt(Dd['E'] ** 2 + j ** 2)
    p, cov, c2o, _ = wls(M, Dd['W'], sig)
    _, _, c2n, _ = wls(model(s, idx), Dd['W'], sig)
    nb = M.shape[1] - 4
    a0 = a0_from_ABFG(*p[nb:]); inc = inc_from_ABFG(*p[nb:])
    FIT[nm] = dict(idx=idx, sig=sig, j=j, p=p, cov=cov, nb=nb)
    lab = {'C': 'C, орбита 477,31 сут', 'A': 'A, внешняя орбита 504,82 сут (внутренняя 17,45 в базе)', 'D': 'D, форма орбиты C (контроль)'}[nm]
    print(f'  {lab}: проходов {len(idx)}, добавочный шум {j:.3f} мсд; параллакс {p[4]:.3f}; '
          f'полуось {a0:.3f} ± {a0_err(p, cov, slice(nb, nb + 4)):.3f} мсд, наклон {inc:.1f}°; хи-квадрат без орбиты {c2n:.1f}, с орбитой {c2o:.1f}')
print(f'  Gaia: C полуось {ORB_C["a0"]:.3f} ± {ORB_C["a0_err"]:.3f}, наклон {ORB_C["inc"]:.1f} ± {ORB_C["inc_err"]:.1f}; A полуось {ORB_A_OUT["a0"]:.3f}, наклон {ORB_A_OUT["inc"]:.1f}')

print()
print('=' * 100)
print(f'2. Ложные тревоги. Сетка: {len(PS)} периодов от 30 до 2500 сут (шаг по частоте 1/(5·охват)), e = 0, 0,2, 0,4, 0,6,')
print(f'   16 моментов периастра: всего {len(TRIALS)} пробных орбит. Одна и та же сетка для настоящих данных и для каждой имитации.')
print('   Мерило: доля хи-квадрата, которую убирает лучшая орбита (R = выигрыш / хи-квадрат без орбиты). Не зависит от выбора шума.')
print('   Модели шума без длинной орбиты:')
print('     g  : нормальный шум с ошибками прохода и добавочным шумом;')
print('     p  : остатки модели С орбитой, перемешанные между проходами;')
print('     s1 : те же остатки, знак меняется целыми группами проходов (разрыв больше 1 сут), порядок сохранён;')
print('     s7 : то же, группы с разрывом больше 7 сут.')
SIMRES = {}
for nm in 'CAD':
    s = STAR[nm]; F = FIT[nm]; Dd = s['D']; idx = F['idx']; sig = F['sig']
    sc = scan(s, idx, sig)
    g_real, c2b = sc.gains(Dd['W'] / sig)
    peaks, Pu, Gu = top_peaks(g_real)
    R_real = g_real.max() / c2b
    # остатки модели с каталожной орбитой (для D: с орбитой C, она почти ничего не убирает)
    res_w = (Dd['W'] - model(s, idx, s['orb']) @ F['p']) / sig
    g1 = groups_by_gap(Dd['T'], 1.0); g7 = groups_by_gap(Dd['T'], 7.0)
    stats = {}
    for mode in ('g', 'p', 's1', 's7'):
        if mode == 'g': Y = RNG.normal(size=(len(idx), NSIM))
        elif mode == 'p': Y = np.stack([RNG.permutation(res_w) for _ in range(NSIM)], 1)
        else:
            gg = g1 if mode == 's1' else g7
            flips = RNG.choice([-1.0, 1.0], size=(gg.max() + 1, NSIM))
            Y = res_w[:, None] * flips[gg]
        Rmax, Gmax = [], []
        for k0 in range(0, NSIM, 250):
            G, C2b = sc.gains(Y[:, k0:k0 + 250])
            Gmax.append(G.max(0)); Rmax.append(G.max(0) / C2b)
        Gmax, Rmax = np.concatenate(Gmax), np.concatenate(Rmax)
        stats[mode] = (Rmax, Gmax)
    SIMRES[nm] = stats
    print()
    print(f'  {nm}: лучшие периоды в настоящих данных: ' + '; '.join(f'{P:.1f} сут (выигрыш {G:.1f})' for P, G in peaks))
    print(f'     настоящие данные: R = {R_real:.3f}, выигрыш {g_real.max():.1f} при хи-квадрате без орбиты {c2b:.1f}; групп >1 сут {g1.max() + 1}, >7 сут {g7.max() + 1}')
    for mode in ('g', 'p', 's1', 's7'):
        Rm, Gm = stats[mode]
        n_ex = int((Rm >= R_real).sum())
        ub = 3.0 / NSIM if n_ex == 0 else None
        txt = f'{n_ex} из {NSIM}' + (f' (верхняя граница 95 %: {100 * ub:.3f} %)' if ub else f' ({100 * n_ex / NSIM:.2f} %)')
        print(f'     {mode:3s}: R в имитациях медиана {np.median(Rm):.3f}, 99-й процентиль {np.percentile(Rm, 99):.3f}, максимум {Rm.max():.3f}; '
              f'не меньше настоящего: {txt}')
    # хвост для гауссова шума: P(max < x) = F_chi2_4(x)^Neff
    Gm = stats['g'][1]
    q = np.linspace(0.5, 0.99, 50)
    xs = np.quantile(Gm, q)
    neff = np.median(np.log(q) / np.log(chi2dist.cdf(xs, 4)))
    fap = neff * chi2dist.sf(g_real.max(), 4)
    print(f'     хвост нормального шума: число независимых проб около {neff:.0f}; вероятность выигрыша {g_real.max():.0f} случайно ~ {fap:.1e}')

print()
print('=' * 100)
print('3. Устойчивость периода и размера орбиты при выкидывании кусков данных и других допущениях')


def best_free(s, idx, sig, Pwin):
    sc = Scanner(base_cols(s['D'], idx, acc=s['acc'], inner=s['inner']) / sig[idx][:, None],
                 lambda P, e, tp: orbit_cols(s['D'], idx, P, e, tp) / sig[idx][:, None], TRIALS)
    g, c2b = sc.gains(s['D']['W'][idx] / sig[idx])
    k = int(np.argmax(g)); P0, e0, tp0 = TRIALS[k]
    # лучший пик в окне вокруг ожидаемого периода
    mask = np.array([Pwin[0] < tr[0] < Pwin[1] for tr in TRIALS])
    kw = int(np.argmax(np.where(mask, g, -1)))
    r = refine(s, idx, sig[idx], *TRIALS[kw])
    a0 = a0_from_ABFG(*r['p'][r['nb']:])
    return dict(Pglob=P0, Pw=r['P'], e=r['e'], a0=a0, gain=c2b - r['c2'], gain_glob=g[k], R=g[k] / c2b)


def fixed_shape(s, idx, sig):
    o = s['orb']; M = model(s, idx, o)
    p, cov, c2, _ = wls(M, s['D']['W'][idx], sig[idx]); nb = M.shape[1] - 4
    return a0_from_ABFG(*p[nb:]), a0_err(p, cov, slice(nb, nb + 4), 1500)


for nm, Pwin in (('C', (380, 600)), ('A', (400, 640))):
    s = STAR[nm]; F = FIT[nm]; Dd = s['D']; idx0 = F['idx']; sig = F['sig']
    print(f'  {nm}: (глобальный лучший период по всей сетке | период в окне {Pwin[0]}-{Pwin[1]} сут после уточнения | полуось при каталожной форме)')
    rows = []
    order = np.argsort(Dd['T'][idx0]); blocks = np.array_split(idx0[order], 6)
    rows.append(('все проходы', idx0))
    for b, blk in enumerate(blocks):
        rows.append((f'без куска {b + 1} из 6 по времени ({Dd["T"][blk].min() / 365.25 + 2017.5:.2f}-{Dd["T"][blk].max() / 365.25 + 2017.5:.2f})',
                     np.setdiff1d(idx0, blk)))
    rows.append(('первая половина по времени', idx0[Dd['T'][idx0] < np.median(Dd['T'][idx0])]))
    rows.append(('вторая половина по времени', idx0[Dd['T'][idx0] >= np.median(Dd['T'][idx0])]))
    dang = np.abs(((Dd['TH'][idx0] - PA_CD) + 90) % 180 - 90)
    rows.append(('скан вдоль линии C-D (угол < 45°)', idx0[dang < 45]))
    rows.append(('скан поперёк линии C-D (угол ≥ 45°)', idx0[dang >= 45]))
    for q in range(4):
        lo = q * 45
        rows.append((f'без сектора угла скана {lo}-{lo + 45}° (по модулю 180)', idx0[~((Dd['TH'][idx0] % 180 >= lo) & (Dd['TH'][idx0] % 180 < lo + 45))]))
    for lab, ii in rows:
        r = best_free(s, ii, sig, Pwin); a0f, a0fe = fixed_shape(s, ii, sig)
        print(f'     {lab:58s} n={len(ii):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} сут, e {r["e"]:.2f}, полуось {r["a0"]:.2f} | {a0f:.2f} ± {a0fe:.2f} мсд')
    # другой шум
    for jj in (0.0, F['j'] * 2):
        sg = np.sqrt(Dd['E'] ** 2 + jj ** 2)
        r = best_free(s, idx0, sg, Pwin); a0f, a0fe = fixed_shape(s, idx0, sg)
        print(f'     {"добавочный шум " + f"{jj:.2f} мсд вместо {F["j"]:.2f}":58s} n={len(idx0):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} сут, e {r["e"]:.2f}, полуось {r["a0"]:.2f} | {a0f:.2f} ± {a0fe:.2f} мсд')
    sg = np.sqrt(Dd['E'] ** 2 + F['j'] ** 2)
    if nm == 'C':
        s2 = dict(s); s2['acc'] = False
        r = best_free(s2, idx0, sg, Pwin)
        print(f'     {"без члена ускорения":58s} n={len(idx0):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} сут, e {r["e"]:.2f}, полуось {r["a0"]:.2f} |')
    else:
        s2 = dict(s); s2['acc'] = True
        r = best_free(s2, idx0, sg, Pwin)
        print(f'     {"с членом ускорения":58s} n={len(idx0):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} сут, e {r["e"]:.2f}, полуось {r["a0"]:.2f} |')
    # все ПЗС, включая не принятые AGIS (те же проходы)
    Dx = load_ast(f'{BASE}/check2/data/ast_{nm}.csv', 'all')
    tid_ok = np.isin(Dx['TID'], Dd['TID'])
    sx = dict(s); sx['D'] = Dx; ix = np.where(tid_ok)[0]
    Mx = model(sx, ix, s['orb']); jx = jitter_for(Mx, Dx['W'][ix], Dx['E'][ix]); sgx = np.sqrt(Dx['E'] ** 2 + jx ** 2)
    r = best_free(sx, ix, sgx, Pwin); a0f, a0fe = fixed_shape(sx, ix, sgx)
    print(f'     {"те же проходы, все ПЗС (и не принятые AGIS)":58s} n={len(ix):3d} | {r["Pglob"]:7.1f} | {r["Pw"]:6.1f} сут, e {r["e"]:.2f}, полуось {r["a0"]:.2f} | {a0f:.2f} ± {a0fe:.2f} мсд')

print()
print('=' * 100)
print('4. Отложенные замеры: подгонка по части данных, предсказание остальных')
print('   Мерило: средний квадрат ошибки предсказания в мсд (взвешенный) и «лишняя» ошибка сверх шума sqrt(<r²> - <σ²>).')
print('   «Строго»: период и форма орбиты заново ищутся только по обучающей части (вся сетка 30-2500 сут), без каталога Gaia.')


def predict(s, tr, te, sig, orb):
    Dd = s['D']
    if orb is None:
        M = model(s, tr); p, *_ = wls(M, Dd['W'][tr], sig[tr]); pr = model(s, te) @ p
    else:
        M = model(s, tr, orb); p, *_ = wls(M, Dd['W'][tr], sig[tr]); pr = model(s, te, orb) @ p
    r = Dd['W'][te] - pr
    w = 1 / sig[te] ** 2
    rms = np.sqrt((w * r ** 2).sum() / w.sum())
    exc = np.sqrt(max(np.mean(r ** 2) - np.mean(sig[te] ** 2), 0))
    return rms, exc


def strict_orbit(s, tr, sig):
    sc = Scanner(base_cols(s['D'], tr, acc=s['acc'], inner=s['inner']) / sig[tr][:, None],
                 lambda P, e, tp: orbit_cols(s['D'], tr, P, e, tp) / sig[tr][:, None], TRIALS)
    g, _ = sc.gains(s['D']['W'][tr] / sig[tr])
    r = refine(s, tr, sig[tr], *TRIALS[int(np.argmax(g))])
    return dict(P=r['P'], e=r['e'], tp=r['tp'])


for nm in 'CAD':
    s = STAR[nm]; F = FIT[nm]; Dd = s['D']; idx = F['idx']; sig = F['sig']
    order = idx[np.argsort(Dd['T'][idx])]
    splits = [('последние 30 % по времени', order[:int(0.7 * len(order))], order[int(0.7 * len(order)):]),
              ('первые 30 % по времени', order[int(0.3 * len(order)):], order[:int(0.3 * len(order))])]
    folds = np.array_split(order, 5)
    for k, fo in enumerate(folds):
        splits.append((f'кусок {k + 1} из 5 по времени', np.setdiff1d(idx, fo), fo))
    tot = {'no': [], 'cat': [], 'strict': []}
    print(f'  {nm} ({"орбита C на D: контроль" if nm == "D" else "своя орбита"}):')
    for lab, tr, te in splits:
        r0 = predict(s, tr, te, sig, None); r1 = predict(s, tr, te, sig, s['orb'])
        so = strict_orbit(s, tr, sig); r2 = predict(s, tr, te, sig, so)
        tot['no'].append(r0); tot['cat'].append(r1); tot['strict'].append(r2)
        print(f'     {lab:28s} (отложено {len(te):2d}): без орбиты {r0[0]:6.3f} (лишняя {r0[1]:.3f}); форма Gaia {r1[0]:6.3f} ({r1[1]:.3f}); '
              f'строго {r2[0]:6.3f} ({r2[1]:.3f}), найден период {so["P"]:.1f} сут')
    m = {k: np.sqrt(np.mean([x[0] ** 2 for x in v[2:]])) for k, v in tot.items()}
    print(f'     итог по 5 кускам: без орбиты {m["no"]:.3f} мсд; с формой Gaia {m["cat"]:.3f}; строго {m["strict"]:.3f}')
