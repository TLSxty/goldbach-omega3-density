"""扫 (nu, t)：找「固定最小素因子 q1 + 筛到 y=z^t」的可行域。

判据：  <F(s(u1))>/t <= 2.0739，其中 s = 5*nu*(1-u1)/t
所需模数水平 theta = log D / log N = nu*(1-u1)
已证区间：theta <= 0.2（引理 B'，Polya-Vinogradov）
"""
import numpy as np
from math import exp

EULER = 0.5772156649015329
EG = 2 * exp(EULER)
P3 = 0.1446570137
TARGET = 0.30 / P3


def Ftable(upto=12.0, h=1e-5):
    n = int(upto / h) + 2
    F = np.empty(n)
    lag = int(round(1.0 / h))
    for i in range(n):
        u = i * h
        if u < 1e-12:
            F[i] = 0.0
        elif u <= 3.0:
            F[i] = EG / u
        else:
            j = i - 1
            if j - lag >= 0 and j - 1 - lag >= 0:
                F[i] = (F[j] * (j * h) + 0.5 * h * (F[j - lag] + F[j - 1 - lag])) / u
            else:
                F[i] = EG / u
    return F, h


def Fat(F, h, u):
    i = int(u / h)
    if i < 0:
        return F[0]
    if i >= len(F) - 1:
        return F[-1]
    f = (u - i * h) / h
    return F[i] * (1 - f) + F[i + 1] * f


def gweight(u1, M=300):
    a, b = u1, (1 - u1) / 2
    hh = (b - a) / M
    s = 0.0
    for i in range(M + 1):
        u2 = a + i * hh
        u3 = 1 - u1 - u2
        v = 1.0 / (u2 * u3) if u2 > 0 and u3 > 0 else 0.0
        w = 1 if i in (0, M) else (4 if i % 2 == 1 else 2)
        s += w * v
    return s * hh / 3 / u1


F, h = Ftable()
m = 260
us = np.linspace(0.2, 1.0 / 3, m + 1)
gs = np.array([gweight(u) for u in us])
norm = np.trapz(gs, us)

print('TARGET = %.5f   (0.30 / P3)' % TARGET)
print('nu    t     <F>     ratio   margin  theta(u1=0.2) theta(u1=1/3)  判定')
best_all = None
for nu in (0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50):
    row = None
    for t in np.arange(0.40, 1.31, 0.05):
        Fs = np.array([Fat(F, h, 5 * nu * (1 - u) / t) for u in us])
        r = np.trapz(gs * Fs, us) / norm / t
        if row is None or r < row[1]:
            row = (t, r)
    t, r = row
    th_hi = nu * (1 - 0.2)
    th_lo = nu * (1 - 1.0 / 3)
    ok = 'PASS' if r <= TARGET else 'FAIL'
    print('%.2f  %.2f  %.5f  %.5f  %.4f   [%.4f, %.4f]      %s'
          % (nu, t, r * t, r, TARGET / r, th_lo, th_hi, ok))
    if best_all is None or r < best_all[2]:
        best_all = (nu, t, r)
print()
print('最佳： nu=%.2f t=%.2f ratio=%.5f margin=%.4f'
      % (best_all[0], best_all[1], best_all[2], TARGET / best_all[2]))
print()
print('关键问题：nu=0.20（即 theta<=0.2，引理 B\' 已证区间）能否 PASS？')
nu = 0.20
for t in (0.3, 0.4, 0.5, 0.6):
    Fs = np.array([Fat(F, h, 5 * nu * (1 - u) / t) for u in us])
    r = np.trapz(gs * Fs, us) / norm / t
    print('   t=%.2f  ratio=%.5f  margin=%.4f  %s'
          % (t, r, TARGET / r, 'PASS' if r <= TARGET else 'FAIL'))
