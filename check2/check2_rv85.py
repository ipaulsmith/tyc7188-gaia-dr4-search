# Проверка 2, шаг 3: откуда пик 85 сут в лучевых скоростях C.
# Данные: data/rvs_C.csv (EPOCH_PARAMETERS_RVS_SINGLE звезды C, Gaia DR4), только rv_validity_flag = true.
# Запуск: cd check2 && /usr/bin/python3 check2_rv85.py
import csv, numpy as np
R = [x for x in csv.DictReader(open('data/rvs_C.csv')) if x['rv_validity_flag'] == 'true']
t = np.array([float(x['obs_time_rv']) for x in R])                      # BJD TCB - 2455197.5
v = np.array([float(x['radial_velocity']) for x in R]); s = np.array([float(x['radial_velocity_error']) for x in R])
P, e, om, TP = 477.30875, 0.21220822, np.radians(57.666378), 2739.375 + 217.90197   # орбита Gaia, периастр от J2017.5

def kep(tt, P=P, e=e, om=om, tp=TP):
    M = 2 * np.pi * (tt - tp) / P; E = M.copy()
    for _ in range(50): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return np.cos(nu + om) + e * np.cos(om)

def wls(X, y, w):
    W = np.sqrt(w); b, *_ = np.linalg.lstsq(X * W[:, None], y * W, rcond=None); return b, np.sum(w * (y - X @ b) ** 2)

def power(tt, y, w, periods):
    out = []
    for p in periods:
        X = np.column_stack([np.ones_like(tt), np.cos(2 * np.pi * tt / p), np.sin(2 * np.pi * tt / p)])
        _, c0 = wls(X[:, :1], y, w); _, c = wls(X, y, w); out.append(c0 - c)
    return np.array(out)

def top(periods, pw, k=4):
    seen = []
    for i in np.argsort(pw)[::-1]:
        if all(abs(periods[i] - q) / q > 0.05 for q in seen): seen.append(periods[i])
        if len(seen) == k: break
    return seen

w = 1 / s ** 2; per = np.linspace(20, 2000, 6000)
print(f'Скоростей {len(t)}, за {np.ptp(t):.0f} сут; медианная ошибка {np.median(s):.2f} км/с')
b, c_orb = wls(np.column_stack([np.ones_like(t), kep(t)]), v, w); _, c0 = wls(np.ones((len(t), 1)), v, w)
print(f'Орбита Gaia с фазой из положений: K {b[1]:.2f} км/с, выигрыш хи-квадрат {c0 - c_orb:.1f}')
pw = power(t, v, w, per)
print('Пики в сырых скоростях, сут:', np.round(top(per, pw), 1), f'(выигрыш на 85: {pw[np.argmin(abs(per - 85.4))]:.1f})')
r = v - np.column_stack([np.ones_like(t), kep(t)]) @ b
pr = power(t, r, w, per)
print('Пики после вычитания орбиты 477 сут:', np.round(top(per, pr), 1), f'(выигрыш на 85: {pr[np.argmin(abs(per - 85.4))]:.1f})')
# окно наблюдений: на каких периодах «звенит» сама расстановка дат
win = power(t, np.sin(2 * np.pi * t / P) * 10, np.ones_like(t), per)
print('Где отзывается чистая синусоида 477 сут при этих датах:', np.round(top(per, win), 1))
# насколько пик 85 сут выделяется: перемешиваем остатки
rng = np.random.default_rng(20261204); mx = []
for _ in range(2000):
    i = rng.permutation(len(t)); mx.append(power(t, r[i], w[i], per[::6]).max())
real = pr.max()
print(f'Сильнейший пик остатков {real:.1f}; в перемешанных данных такой или сильнее в {np.mean(np.array(mx) >= real):.1%} случаев')

# Другой инструмент: спектр C в GALAH DR4 (12.04.2014, MJD 56759.47), RV 18,06 ± 0,26 (allstar), 17,52 ± 0,30 (один спектр)
tg = 56759.47 + 2400000.5 - 2455197.5
pred = b[0] + b[1] * kep(np.array([tg]))[0]
rng2 = np.random.default_rng(7); sims = []
cov = np.linalg.inv((np.column_stack([np.ones_like(t), kep(t)]) * np.sqrt(w)[:, None]).T @ (np.column_stack([np.ones_like(t), kep(t)]) * np.sqrt(w)[:, None]))
for _ in range(4000):
    Pp = rng2.normal(P, 1.517); ee = min(max(rng2.normal(e, 0.054), 0), 0.9); oo = rng2.normal(om, np.radians(20.4)); tpp = rng2.normal(TP, 25.85)
    bb = rng2.multivariate_normal(b, cov)
    sims.append(bb[0] + bb[1] * kep(np.array([tg]), Pp, ee, oo, tpp)[0])
sims = np.array(sims)
print(f'GALAH 2014: орбита предсказывает {pred:.1f} км/с (разброс {np.percentile(sims, 16):.1f} до {np.percentile(sims, 84):.1f}), среднее Gaia {b[0]:.1f}; измерено 17,5 до 18,1')
print(f'   орбита на дату GALAH (от {sims.min():.1f} до {sims.max():.1f}); доля предсказаний выше 17,0: {np.mean(sims > 17.0):.0%}')
