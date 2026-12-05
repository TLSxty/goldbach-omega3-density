"""优化筛限 y = z^t 与筛水平 D = N^theta 的乘积常数。

链条（固定最小素因子 s = q1）：
   T <= sum_{q1} M_{q1} * V(y) * F(s_q1)
       s_q1 = log D_q1 / log y,  D_q1 = x_q1^nu,  x_q1 = 2N/(3 q1)
       theta(u1) = nu * (1 - u1)   （u1 = log q1 / log N）
   N3 = sum_{q1} M_{q1}
   目标： T <= 2.0739 * V(z) * N3

于是判据是  <F(s(u1))> * V(y)/V(z) <= 2.0739，  V(y)/V(z) ~ 1/t
即  <F(5*nu*(1-u1)/t)> / t  <= 2.0739

权重 g(u1) = (1/u1) * int_{u2=u1}^{(1-u1)/2} du2 / (u2*(1-u1-u2))
"""
import numpy as np
from math import exp, log, gamma as _g

EULER = 0.5772156649015329
EG = 2 * exp(EULER)          # 3.5621448
P3 = 0.1446570137
TARGET = 0.30 / P3           # 2.07390


def Ftable(upto=8.0, h=1e-5):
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
            # (uF)' = F(u-1)  =>  uF(u) = (u-h)F(u-h) + h/2*(F(u-h-1)+F(u-2h-1))... 中点
            j = i - 1
            if j - lag >= 0 and j - 1 - lag >= 0:
                F[i] = (F[j] * (j * h) + 0.5 * h * (F[j - lag] + F[j - 1 - lag])) / u
            else:
                F[i] = EG / u
    return F, h


def Fat(F, h, u):
    i = int(u / h)
    if i < 0:
        return 0.0
    if i >= len(F) - 1:
        return F[-1]
    f = (u - i * h) / h
    return F[i] * (1 - f) + F[i + 1] * f


def gweight(u1, M=400):
    """(1/u1) * int_{u1}^{(1-u1)/2} du2/(u2*(1-u1-u2))。"""
    a, b = u1, (1 - u1) / 2
    if b - a < 1e-12:
        return 0.0
    hh = (b - a) / M
    s = 0.0
    for i in range(M + 1):
        u2 = a + i * hh
        u3 = 1 - u1 - u2
        v = 1.0 / (u2 * u3) if u2 > 0 and u3 > 0 else 0.0
        w = 1 if i in (0, M) else (4 if i % 2 == 1 else 2)
        s += w * v
    return s * hh / 3 / u1


def run(nu, tag, ts=(0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0)):
    F, h = Ftable()
    m = 300
    us = np.linspace(0.2, 1.0 / 3, m + 1)
    gs = np.array([gweight(u) for u in us])
    norm = np.trapz(gs, us)
    print('=== %s  (nu=%.4f)   Target=%.5f   int g = %.6f' % (tag, nu, TARGET, norm))
    print('   t     <F>      <F>/t   判定     D=N^theta 范围')
    best = None
    for t in ts:
        Fs = np.array([Fat(F, h, 5 * nu * (1 - u) / t) for u in us])
        avg = np.trapz(gs * Fs, us) / norm
        r = avg / t
        th0 = nu * (1 - 0.2)
        th1 = nu * (1 - 1.0 / 3)
        ok = 'PASS' if r <= TARGET else 'FAIL'
        print('  %.2f   %.5f   %.5f   %s   [%.4f, %.4f]' % (t, avg, r, ok, th1, th0))
        if best is None or r < best[1]:
            best = (t, r)
    print('  BEST t=%.2f  ratio=%.5f  margin=%.4f' % (best[0], best[1], TARGET / best[1]))
    print()


if __name__ == '__main__':
    run(0.5, 'BV  (level 1/2)')
    run(4.0 / 7, 'BFI (level 4/7)')
    run(2.0 / 3, 'tau2 (level 2/3)')
    run(1.0, 'full (level 1, reference)')
