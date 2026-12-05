# -*- coding: utf-8 -*-
"""
l2osplit.py   优化 well-factorable 的因子拆分 (D1, D2)

背景（本轮的口径裁定）：

  BFI / Maynard 2020 Thm A 的 well-factorable 权是 lambda = alpha * beta，
  其中 supp(alpha) 子集 [1, D1]、supp(beta) 子集 [1, D2]，且 D1 * D2 <= N^theta。
  【两个因子都必须有界，且乘积受限于水平】——"只要 Q <= N^theta" 的宽版是错的，
  因为 q = ab 中的小因子 a 可以小到 z，大因子 b 可以大到 N^theta / z，
  此时 b 超过 D2，无法被 beta 的支撑覆盖。

  对一个具体的 q = ab（a <= b），它被覆盖当且仅当
        a <= D1  且  b <= D2
  所以给定水平 theta，可选的 flex 集合为
        flex(mu) = {Q = ab : a <= N^mu, b <= N^(theta-mu)}
  其中 mu 是拆分参数，取值须满足 z = N^0.2 <= N^mu 且 mu <= theta/2。

  旧脚本 l2l2c.py 只取了对称点 mu = theta/2，等价于 flex = {b <= N^(theta/2)}，
  这是【次优】的：把 mu 调大（小因子放宽）可以多覆盖一批 a 较大、b 略超 N^(theta/2)
  的模数。本脚本扫描 mu 找最优。

输出：
  (1) 每个 theta 下的最优 mu、#flex、SigmaE_flex/|C|、尾部的 max A/E 与 SigmaE^2
  (2) L2 账本：lambda 需求 vs 实测
  (3) 与对称点 mu=theta/2 的对比

用法: python l2osplit.py 8
"""
import sys
import numpy as np
from math import isqrt


def sieve_bool(n):
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    n = int(n)
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool)
    rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    As, Bs = [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            As.append(a)
            Bs.append(int(b))
    Qs = np.array([x * y for x, y in zip(As, Bs)], dtype=np.int64)
    order = np.argsort(Qs)
    Qs = Qs[order]
    As = np.array(As, dtype=np.int64)[order]
    Bs = np.array(Bs, dtype=np.int64)[order]
    A = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        st = int(Q) * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
    E = nC / Qs.astype(float)
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, A=A, E=E)


def run(N):
    d = setup(N)
    nC, Qs, A, E = d["nC"], d["Qs"], d["A"], d["E"]
    As, Bs = d["As"], d["Bs"]
    lg = np.log10(N)

    sE = E.sum()
    sE2 = (E * E).sum()
    Allowed = (0.30 * nC - sE) ** 2 / len(Qs)

    print("=" * 108)
    print("N=%.0e  |C|=%d  #Q=%d  z=%d  Qmax=%d=N^%.4f"
          % (N, nC, len(Qs), d["z"], Qs.max(), np.log10(Qs.max()) / lg))
    print("  sumE/|C|=%.6f  sumE^2/|C|=%.4f  Allowed/|C|=%.6f  max A/E=%.4f"
          % (sE / nC, sE2 / nC, Allowed / nC, (A / E).max()))
    print()

    la = np.log10(As.astype(float)) / lg
    lb = np.log10(Bs.astype(float)) / lg

    thetas = [0.50, 0.525, 0.55, 4 / 7, 0.60, 5 / 8, 0.65]

    print("  【1】每个 theta 下扫描 mu，找最大覆盖（以 SigmaE_flex 为准）")
    print("  %-8s %-14s %6s %12s %12s %8s" %
          ("theta", "mu*(最优)", "#flex", "E_flex/|C|", "E2_tail/|C|", "maxA/E尾"))
    print("  " + "-" * 78)
    best = {}
    for th in thetas:
        rows = []
        mus = np.arange(0.20, th / 2 + 1e-9, 0.005)
        for mu in mus:
            m = (la <= mu + 1e-9) & (lb <= th - mu + 1e-9)
            rows.append((E[m].sum(), mu, int(m.sum())))
        rows.sort(reverse=True)
        sf, mu, nf = rows[0]
        mt = np.ones(len(Qs), bool)
        for mu2, val in [(0, 0)]:
            pass
        mstar = (la <= mu + 1e-9) & (lb <= th - mu + 1e-9)
        tail = ~mstar
        mx = (A[tail] / E[tail]).max() if tail.any() else 1.0
        e2t = (E[tail] ** 2).sum() if tail.any() else 0.0
        best[th] = (mu, mstar, mx, e2t)
        print("  %-8.4f %-14s %6d %12.6f %12.4f %8.4f"
              % (th, "mu=%.3f" % mu, nf, sf / nC, e2t / nC, mx))

    print()
    print("  【2】L2 账本（尾部用 (lambda-1)^2 * SigmaE^2）")
    print("  %-8s %-8s %6s %12s %12s %10s %14s %8s" %
          ("theta", "mu*", "#tail", "E2_tail/|C|", "D2_head/|C|", "预算/|C|", "lambda需", "判定"))
    print("  " + "-" * 96)
    for th in thetas:
        mu, mstar, mx, e2t = best[th]
        head = mstar
        tail = ~mstar
        d2h = ((A[head] - E[head]) ** 2).sum() / nC if head.any() else 0.0
        bud = Allowed / nC - d2h
        if e2t <= 0:
            need = 1e9
        else:
            need = 1 + (bud * nC / e2t) ** 0.5 if bud > 0 else 0.0
        ok = "PASS" if need >= mx else "FAIL"
        print("  %-8.4f %-8.3f %6d %12.4f %12.4f %10.4f %14.3f %8s"
              % (th, mu, int(tail.sum()), e2t / nC, d2h, bud, need, ok))

    print()
    print("  【3】与对称拆分 mu = theta/2 对比（theta = 4/7, 3/5, 5/8）")
    print("  %-8s %-10s %6s %12s | %-10s %6s %12s" %
          ("theta", "mu对称", "#flex", "E_flex/|C|", "mu最优", "#flex", "E_flex/|C|"))
    print("  " + "-" * 86)
    for th in [4 / 7, 0.60, 5 / 8]:
        mu_s = th / 2
        m_s = (lb <= th - mu_s + 1e-9) & (la <= mu_s + 1e-9)
        mu_o, m_o, _, _ = best[th]
        print("  %-8.4f %-10.3f %6d %12.6f | %-10.3f %6d %12.6f"
              % (th, mu_s, int(m_s.sum()), E[m_s].sum() / nC,
                 mu_o, int(m_o.sum()), E[m_o].sum() / nC))


def main():
    es = [int(x) for x in sys.argv[1:]] or [8]
    for e in es:
        run(10 ** e)


if __name__ == "__main__":
    main()
