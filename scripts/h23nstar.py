#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""h23nstar.py —— 把 z = N^{1/n} 的 n 当作参数，求「允许的最小分布水平」最优值。

背景
----
主证明取 z = N^{1/5}，n = 5。此时线性筛的筛维参数 s = log D / log z，
取 D = N^{1/2} 得 s = 5/2，bound = P3*F(5/2)/(1-2*eta) = 0.206248 < 0.30。

本文档研究的问题：换 n 能否降低「门槛分布水平」theta_min ——
即只要 theta >= theta_min，主定理就仍然成立。

三个量随 n 变化
--------------
    P3(n)  = J3(n) / sum_{k<=4} J_k(n)          （截断归一化，保守）
    eta_n  = exp(-n log n)                      （基本引理残余，s -> n）
    F(s)   = 2 e^gamma / s
    bound  = P3(n) * F(s) * (1+eta_n)/(1-eta_n)

约束：s = n * theta，而线性筛基本引理只在 1 <= s <= 3 成立
（s >= 1 是硬性下限；s <= 3 只影响 n <= 6 的范围，本脚本覆盖到 n = 6）。

于是
    bound(n, theta) = P3(n) * 2 e^gamma / max(1, n*theta) * (1+eta_n)/(1-eta_n)
    theta_min(n)    = max(1, s*(n)) / n,   s*(n) 解 bound(n, s/n) = 0.30

结论
----
    s*(n) 单调递减，在 n* = 4.2132612825 处恰好等于 1。
    最优 theta_min = 1/n* = 0.2373458309
    对比 n = 5 的 0.343746，降幅 30.95%（比值 1.4483）。

注意：theta_min 里**没有**包含 |C_N| 密度随 z 下降的代价。见 docs/30 §3.1 的三条
未付代价 —— 本脚本只回答「余量够不够」，不回答「换 z 划不划算」。

J_k 的递推（通式，n = 5 时退化为 27-补篇C 的数值）
--------------------------------------------------
    J1(n) = 1
    J2(n) = log(n-1)
    J3(n) = (1/3) * int_0^{1-3/n} log(1+n*s) / ((1-2/n-s)(2/n+s)) ds
    J4(n) = (1/6) * int_{2/n}^{1-2/n} log(n*a-1)*log(n-1-n*a) / (a*(1-a)) da

自检：n = 5 时 J3 = 0.4060916335、J4 = 0.0148863467（与 27-补篇C 逐位一致）。
"""

from mpmath import mp, mpf, quad, log, exp, euler, findroot

mp.dps = 25

GAMMA = euler
ZG = 2 * exp(GAMMA)          # 2 e^gamma = 3.562144835980396
TARGET = mpf("0.30")


def J3(n):
    """三维体积积分的通式，化成一维。区间 [0, 1-3/n]。"""
    n = mpf(n)
    hi = 1 - 3 / n
    if hi <= 0:
        return mpf(0)
    f = lambda s: log(1 + n * s) / ((1 - 2 / n - s) * (2 / n + s))
    return quad(f, [0, hi / 2, hi]) / 3


def J4(n):
    """被积函数单峰，峰在区间中点，必须分段否则界宽 30 倍。"""
    n = mpf(n)
    lo, hi = 2 / n, 1 - 2 / n
    if hi <= lo:
        return mpf(0)
    f = lambda a: log(n * a - 1) * log(n - 1 - n * a) / (a * (1 - a))
    return quad(f, [lo, (lo + hi) / 2, hi]) / 6


def P3(n):
    n = mpf(n)
    j3 = J3(n)
    total = mpf(1) + log(n - 1) + j3 + J4(n)
    return j3 / total


def eta(n):
    n = mpf(n)
    return exp(-n * log(n))


def bound(n, theta):
    n = mpf(n)
    s = max(mpf(1), n * theta)
    e = eta(n)
    return P3(n) * (ZG / s) * (1 + e) / (1 - e)


def smin(n):
    """解 bound = 0.30 所需的筛维参数 s（可以 < 1，表示约束不起作用）。"""
    n = mpf(n)
    e = eta(n)
    return P3(n) * ZG * (1 + e) / (1 - e) / TARGET


def theta_min(n):
    return max(mpf(1), smin(n)) / mpf(n)


def main():
    print("n      P3(n)        s*(n)     theta_min   由谁决定")
    print("-" * 62)
    for nt in ["4.10", "4.15", "4.20", "4.21", "4.22", "4.25", "4.35", "4.50",
               "4.75", "5.00", "5.50", "6.00"]:
        n = mpf(nt)
        s = smin(n)
        who = "s>=1" if s <= 1 else "s*(n)"
        print("%-5s  %.9f  %.6f  %.6f   %s"
              % (nt, float(P3(n)), float(s), float(theta_min(n)), who))

    nstar = findroot(lambda t: smin(t) - 1, mpf("4.213"))
    print()
    print("交界点 n*      = %.10f" % float(nstar))
    print("  P3(n*)      = %.10f" % float(P3(nstar)))
    print("  eta(n*)     = %.3e" % float(eta(nstar)))
    print("  theta_min   = 1/n* = %.10f" % float(1 / nstar))
    print()
    tn5 = theta_min(mpf(5))
    ratio = float(tn5 / theta_min(nstar))
    drop = (1 - 1 / ratio) * 100
    print("对比 n = 5     : theta_min = %.10f" % float(tn5))
    print("比值           : %.4f 倍" % ratio)
    print("降幅           : %.2f%%   (1 - 1/%.4f)" % (drop, ratio))
    print()
    print("提醒：theta_min 不含 |C_N| 密度随 z 下降的代价，见 docs/30 §3.1。")


if __name__ == "__main__":
    main()
