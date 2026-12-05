"""J_k 的精确计算（修正区域边界后的最终版）。

区域（排序 u1<=...<=uk, u_i>=1/5, sum=1）：
  令 a_i = u_i - 1/5 >= 0，则 sum a_i = 1 - k/5。
  k=2: sum a = 0.6,  a1 <= a2  =>  a1 in [0, 0.3]
  k=3: sum a = 0.4,  a1<=a2<=a3 => a1 in [0, 0.4/3], a2 in [a1, (0.4-a1)/2]
  k=4: sum a = 0.2,  a1<=a2<=a3<=a4 => a1 in [0, 0.2/4],
                                     a2 in [a1, (0.2-a1)/3],
                                     a3 in [a2, (0.2-a1-a2)/2]
被积 1/prod(u_i)。
"""
import numpy as np
from math import log, exp

GAMMA = 0.5772156649015329
TWO_G = 2.0 * exp(GAMMA)


def sw(n):
    """Simpson 权重（不含 h），n 为偶数。"""
    w = np.ones(n + 1)
    w[1:n:2] = 4.0
    w[2:n:2] = 2.0
    return w / 3.0


def J2():
    return log(4.0)


def J3(M=2000):
    ahi = 0.4 / 3.0
    ha = ahi / M
    outer = np.zeros(M + 1)
    for i in range(M + 1):
        ai = i * ha
        blo, bhi = ai, (0.4 - ai) / 2.0
        if bhi <= blo:
            continue
        n = max(2, 2 * int((bhi - blo) / ha / 2))
        h = (bhi - blo) / n
        bb = blo + np.arange(n + 1) * h
        v = 1.0 / ((0.2 + ai) * (0.2 + bb) * (0.6 - ai - bb))
        outer[i] = h * float(np.dot(sw(n), v))
    return ha * float(np.dot(sw(M), outer))


def J4(M=160):
    ahi = 0.2 / 4.0
    ha = ahi / M
    o1 = np.zeros(M + 1)
    for i in range(M + 1):
        ai = i * ha
        blo, bhi = ai, (0.2 - ai) / 3.0
        if bhi <= blo:
            continue
        n1 = max(2, 2 * int((bhi - blo) / ha / 2))
        h1 = (bhi - blo) / n1
        bb = blo + np.arange(n1 + 1) * h1
        w1 = sw(n1)
        mid = np.zeros(n1 + 1)
        for j, bj in enumerate(bb):
            clo, chi = bj, (0.2 - ai - bj) / 2.0
            if chi <= clo:
                continue
            n2 = max(2, 2 * int((chi - clo) / ha / 2))
            h2 = (chi - clo) / n2
            cc = clo + np.arange(n2 + 1) * h2
            v = 1.0 / ((0.2 + ai) * (0.2 + bj) * (0.2 + cc)
                       * (0.4 - ai - bj - cc))
            mid[j] = h2 * float(np.dot(sw(n2), v))
        o1[i] = h1 * float(np.dot(w1, mid))
    return ha * float(np.dot(sw(M), o1))


def J5(M=60):
    """k=5 仅供参考（Omega=5 在 I_z 里不出现，但可用于 sum 校验）。"""
    ahi = 0.0 / 5.0  # sum a = 1 - 5/5 = 0 -> 单点
    return 0.0


def Ftable(upto, h):
    n = int(upto / h) + 1
    lag = int(round(1.0 / h))
    F = np.zeros(n + 2)
    for i in range(1, n + 1):
        u = i * h
        if u <= 3.0:
            F[i] = TWO_G / u
    for i in range(1, n + 1):
        u = i * h
        if u <= 3.0:
            continue
        F[i] = (F[i - 1] * (i - 1) * h
                + 0.5 * h * (F[i - 1 - lag] + F[i - 2 - lag])) / (i * h)
    return F, h


def Fat(F, h, u):
    i = u / h
    k = int(i)
    return F[k] + (F[k + 1] - F[k]) * (i - k)


if __name__ == '__main__':
    print('--- J_k ---')
    j1 = 1.0
    j2 = J2()
    j3 = J3(1600)
    j4 = J4(160)
    print('J1 = %.12f' % j1)
    print('J2 = %.12f   (ln4 = %.12f)' % (j2, log(4.0)))
    print('J3 = %.12f' % j3)
    print('J4 = %.12f' % j4)
    S = j1 + j2 + j3 + j4
    print('sum= %.12f   (5e^-gamma = %.12f)  rel = %.3e'
          % (S, 5 * exp(-GAMMA), abs(S / (5 * exp(-GAMMA)) - 1)))
    P3 = j3 / S
    print('P3 = %.12f' % P3)
    print()
    print('--- F ---')
    F, h = Ftable(8.0, 5e-6)
    for u in (2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0):
        print('  F(%.1f) = %.7f' % (u, Fat(F, h, u)))
    print('  F(4) 闭式 = %.7f' % (TWO_G * (1 + log(1.5)) / 4))
    print()
    print('--- 界（s = 5*theta，D = z^(5 theta)，z = N^(1/5)）---')
    print('  theta    s      F(s)      P3*F      余量')
    for th in (0.2, 0.25, 1 / 3, 0.3435, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7):
        s = 5 * th
        if s <= 1.0:
            Fv = TWO_G / s
        else:
            Fv = Fat(F, h, s)
        b = P3 * Fv
        print('  %.4f  %5.3f  %8.5f  %9.6f   %6.3f'
              % (th, s, Fv, b, 0.30 / b))
    print()
    print('--- 实算（D = z，即 s = log(N/3)/log z ~ 4.7-4.8）---')
    for N, Iz, N3, C, T in ((10**7, 545289, 60510, 158418, 17515),
                            (10**8, 4957370, 618183, 1305242, 162830)):
        Fv = 1.248612
        print('  N=1e%d: N3/Iz=%.6f  N3*F=%.1f  (T=%d)  真比值=%.6f  上界=%.6f 余量 %.3f'
              % (int(round(log(N, 10))), N3 / Iz, N3 * Fv, T, T / C,
                 (N3 / Iz) * Fv, 0.30 / ((N3 / Iz) * Fv)))
