# -*- coding: utf-8 -*-
"""
g9p3.py (v2, 修正几何) -- 独立重算 P_k 渐近极限 + 判定 N3-权 Selberg 的渐近余量

几何（关键，v1 写错了）：
  计数 N^{Sum u} prod du_i/u_i 是对 u_1+...+u_k = 1 的 (k-1) 维曲面。
  u_i = 0.2 + a_i (a_i>=0)，则 Sum a_i = 1 - 0.2k。
  k=2: a1+a2 = 0.6  → a1 in [0,0.6]
  k=3: a1+a2+a3 = 0.4, 2 维单纯形
  k=4: a1+...+a4 = 0.2, 3 维单纯形
  J_k = (1/k!) * ∫_{曲面} prod da_i / prod u_i

校验：Sum_k J_k 应等于 lnN * prod_{p<=z}(1-1/p)（Buchstab 恒等式的渐近形式）。
"""
import numpy as np
from math import log, exp

GAMMA = 0.5772156649015329


def simpson_1d(vals, h):
    n = len(vals) - 1
    return h / 3 * (vals[0] + vals[-1] + 4 * vals[1:-1:2].sum() + 2 * vals[2:-1:2].sum())


def J2(M=200000):
    a = np.linspace(0.0, 0.6, M + 1)
    v = 1.0 / ((0.2 + a) * (0.8 - a))
    return simpson_1d(v, 0.6 / M)


def J3(M=3000):
    a = np.linspace(0.0, 0.4, M + 1)
    ha = 0.4 / M
    outer = np.empty(M + 1)
    for i, ai in enumerate(a):
        r = 0.4 - ai
        if r <= 1e-15:
            outer[i] = 0.0
            continue
        b = np.linspace(0.0, r, M + 1)
        v = 1.0 / ((0.2 + ai) * (0.2 + b) * (0.6 - ai - b))
        outer[i] = simpson_1d(v, r / M)
    return simpson_1d(outer, ha)


def J4(M=140):
    a = np.linspace(0.0, 0.2, M + 1)
    ha = 0.2 / M
    lvl1 = np.empty(M + 1)
    for i, ai in enumerate(a):
        r1 = 0.2 - ai
        if r1 <= 1e-15:
            lvl1[i] = 0.0
            continue
        b = np.linspace(0.0, r1, M + 1)
        acc = np.empty(M + 1)
        for j, bj in enumerate(b):
            r2 = 0.2 - ai - bj
            if r2 <= 1e-15:
                acc[j] = 0.0
                continue
            c = np.linspace(0.0, r2, M + 1)
            v = 1.0 / ((0.2 + ai) * (0.2 + bj) * (0.2 + c) * (0.4 - ai - bj - c))
            acc[j] = simpson_1d(v, r2 / M)
        lvl1[i] = simpson_1d(acc, r1 / M)
    return simpson_1d(lvl1, ha)


def mertens_prod(z):
    s = np.ones(z + 1, bool)
    s[:2] = False
    for i in range(2, int(z ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    ps = np.nonzero(s)[0]
    return float(np.prod(1.0 - 1.0 / ps))


# ---------------- V(D) 精确（筛法，cumsum 不 off-by-one）----------------
def Vtable(N, Dmax, z):
    """mode A: h=1/(p-2) for 3<=p<=z, h=1/(p-1) for p>z; p|N -> 0; p=2 -> 0"""
    g = np.ones(Dmax + 1)
    sf = np.ones(Dmax + 1, bool)
    sf[0] = False
    if Dmax >= 1:
        sf[1] = True
    # 素数表
    pr = np.ones(Dmax + 1, bool)
    pr[:2] = False
    for i in range(2, int(Dmax ** 0.5) + 1):
        if pr[i]:
            pr[i * i::i] = False
    for p in np.nonzero(pr)[0]:
        p = int(p)
        if p == 2:
            continue
        if N % p == 0:
            g[p::p] = 0.0
        else:
            h = 1.0 / (p - 2) if p <= z else 1.0 / (p - 1)
            g[p::p] *= (1.0 + h)
        if p * p <= Dmax:
            sf[p * p::p * p] = False
    g[~sf] = 0.0
    g[0] = 0.0
    return np.cumsum(g)


def V_at(V, D):
    return float(V[min(D, len(V) - 1)])


if __name__ == "__main__":
    S2, S3, S4 = J2(), J3(), J4()
    J1 = 1.0
    J2v, J3v, J4v = S2 / 2, S3 / 6, S4 / 24
    print("=== J_k 独立重算 ===")
    print(f"  J2^surf={S2:.6f}  J2={J2v:.6f}   (l2limit 1.386293 = ln4 = {log(4):.6f})")
    print(f"  J3^surf={S3:.6f}  J3={J3v:.6f}   (l2limit 0.404184)")
    print(f"  J4^surf={S4:.6f}  J4={J4v:.6f}   (l2limit 0.014814)")
    SJ = J1 + J2v + J3v + J4v
    print(f"  Sum J = {SJ:.6f}   (l2limit 2.805291)")

    print("\n=== 校验 Sum J == lnN * prod_{p<=z}(1-1/p)  [应为 1+O(1/lnN)] ===")
    for e, z in [(7, 25), (8, 39), (9, 63), (12, 251), (18, 3981), (25, 10000)]:
        lnN = log(10.0 ** e)
        m = mertens_prod(z)
        print(f"  N=1e{e:<2d} z={z:<6d} lnN*prod={lnN*m:9.6f}  SumJ={SJ:9.6f}  ratio={lnN*m/SJ:.6f}")

    P = np.array([J1, J2v, J3v, J4v]) / SJ
    print("\n=== P_k 极限 ===")
    print("  本脚本:    " + "  ".join(f"{p:.6f}" for p in P))
    print("  l2limit:   0.356469  0.494171  0.144079  0.005281")
    print(f"  --> P3 = {P[2]:.6f}")

    meas = {7: (0.396601, 0.489988, 0.110969, 0.002443),
            8: (0.379711, 0.491970, 0.124700, 0.003619)}
    print("\n=== 实测 P_k 与极限之差（应向 0 收敛）===")
    for e, v in meas.items():
        print(f"  N=1e{e}: " + "  ".join(f"{x-p:+.6f}" for x, p in zip(v, P)))

    # ---------------- 渐近余量 ----------------
    KAPPA_EMP = 0.5649
    DELTA_LN = 1.8425
    print("\n=== 渐近余量 margin = 0.30*delta*V(sqrtN)/P3 ===")
    print(f"  解析: V(D) ~ kappa*lnD, delta=DELTA_LN/lnN, D=sqrt(2N/3)")
    print(f"  margin_inf = 0.30*DELTA_LN*kappa*0.5/P3 = "
          f"{0.30*DELTA_LN*KAPPA_EMP*0.5/P[2]:.4f}")
    print(f"  所需 theta_min = P3/(0.30*DELTA_LN*kappa) = {P[2]/(0.30*DELTA_LN*KAPPA_EMP):.4f}"
          f"   (上限 0.5)")

    print("\n=== V(D) 与 kappa 在多尺度上的直接核验（这是余量判决的真正依据）===")
    print(f"  {'N':>7s} {'z':>6s} {'D=sqrt(2N/3)':>13s} {'V(D)':>9s} {'V/lnD':>7s} "
          f"{'P3_used':>8s} {'need V':>9s} {'margin':>7s}")
    for e in (6, 7, 8, 9, 10):
        N = 10 ** e
        z = int(N ** 0.2)
        D = int((2 * N / 3) ** 0.5)
        V = Vtable(N, D, z)
        vD = V_at(V, D)
        lnD = log(D)
        p3 = {6: 0.1050, 7: 0.110969, 8: 0.124700, 9: 0.1300, 10: 0.1330}.get(e, P[2])
        lnN = log(float(N))
        delta = DELTA_LN / lnN
        needV = p3 / (0.30 * delta)
        print(f"  1e{e:<5d} {z:6d} {D:13d} {vD:9.4f} {vD/lnD:7.4f} "
              f"{p3:8.5f} {needV:9.4f} {vD/needV:7.4f}")
