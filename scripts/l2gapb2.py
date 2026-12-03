# -*- coding: utf-8 -*-
"""
l2gapb2.py   缺口 B 的两段各自需要多强的分布水平

背景：l2gapb.py 已证
    Σ(A-E)² ≤ 2Σ(P-E0)² + 2Σ(R-c)²  =: 2·(I) + 2·(II)
且 1e8/1e9 上 2(I)+2(II) 都落在 L² 预算内。
本脚本回答：把 (I)(II) 各自截断在 Q ≤ N^θ，剩下的用平凡界，θ 最小能到多少？

  (I)  的可用工具：arXiv:2509.04883 引理 A.1（BDH 短区间均方），模数到 X^{1/2}。
  (II) 的结构：R_Q = Σ_{d|P(z)} μ(d)·N_{Qd}（容斥展开），其中 N_m = #{p : m|N-p}。
       要控 Σ(R-c)² 需要对模数 Qd（d|P(z)）的第二矩，最大 Qd ~ N^{θ+0.2}。
       **除非利用容斥的抵消，否则 (II) 天然比 (I) 高 0.2 个指数。**

输出：
  (1) (I)(II) 各自的 Σ·/|C|、按 Q 的集中度（5/25/50/90% 分位落在 N^?）
  (2) 截断 θ 扫描：θ 以下用真实值，θ 以上用平凡界（(P-E0)²≤E0²、(R-c)²≤c²），
      看两段合计何时 ≤ 预算
  (3) 换算：若要 (II) 走容斥，需要的模数水平 = θ + 0.2，与已知定理对照

用法: python l2gapb2.py 8 [9]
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
    Pp = isp[N - mv]
    Cp = Pp & rghv[mv]
    nP = int(Pp.sum())
    nC = int(Cp.sum())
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
    A = np.zeros(len(Qs))
    P = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = Q * ((LO + Q - 1) // Q) - LO
        if st < len(Cp):
            A[i] = Cp[st::Q].sum()
            P[i] = Pp[st::Q].sum()
    return dict(N=N, z=z, nP=nP, nC=nC, Qs=Qs, A=A, P=P)


def run(N):
    d = setup(N)
    nP, nC, Qs, A, P = d["nP"], d["nC"], d["Qs"], d["A"], d["P"]
    E = nC / Qs.astype(float)
    E0 = nP / Qs.astype(float)
    R = P - A
    c = (nP - nC) / Qs.astype(float)
    D0 = P - E0
    DR = R - c
    w1 = D0 * D0          # (I) 的贡献
    w2 = DR * DR          # (II) 的贡献
    lgN = np.log10(N)

    sE = E.sum()
    budget = (0.30 * nC - sE) ** 2 / len(Qs)

    print("=" * 100)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  L² 预算=%.6f|C|"
          % (N, d["z"], nC, len(Qs), budget / nC))
    print()

    print("  【1】两段的量级与集中度")
    print("    (I)  Σ(P-E0)²/|C| = %.6f   Γ0=%.4f" % (w1.sum() / nC, w1.sum() / E0.sum()))
    print("    (II) Σ(R-c)²/|C|  = %.6f   ΓR=%.4f" % (w2.sum() / nC, w2.sum() / sE))
    print("    2(I)+2(II)       = %.6f   （预算 %.6f，余量 %.2f 倍）"
          % (2 * (w1.sum() + w2.sum()) / nC, budget / nC,
             budget / (2 * (w1.sum() + w2.sum()))))
    print()

    order = np.argsort(Qs)
    for lab, w, unit in (("(I)", w1, E0), ("(II)", w2, c)):
        cw = np.cumsum(w[order])
        tot = cw[-1]
        print("    %s 的集中度（累计占比达到 x%% 时的 Q）" % lab)
        for frac in (0.05, 0.25, 0.50, 0.90):
            idx = int(np.searchsorted(cw, frac * tot))
            idx = min(idx, len(Qs) - 1)
            Qc = Qs[order][idx]
            print("      %2d%%  Q ≤ %9d = N^{%.3f}" % (int(frac * 100), Qc,
                                                     np.log10(Qc) / lgN))
    print()

    print("  【2】截断扫描（θ 以下用真实值，以上用平凡界）")
    print("    %-8s %-12s %-12s %-12s %-12s %s"
          % ("θ", "(I)真实", "(I)平凡", "(II)真实", "(II)平凡", "合计/预算"))
    for th in (0.40, 0.45, 0.50, 0.525, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70):
        m = Qs <= N ** th
        i1 = w1[m].sum() + (E0[~m] ** 2).sum()
        i2 = w2[m].sum() + (c[~m] ** 2).sum()
        tot2 = 2 * (i1 + i2)
        print("    %-8.4f %-12.4f %-12.4f %-12.4f %-12.4f %.3f%s"
              % (th, w1[m].sum() / nC, (E0[~m] ** 2).sum() / nC,
                 w2[m].sum() / nC, (c[~m] ** 2).sum() / nC,
                 tot2 / budget, "  PASS" if tot2 <= budget else ""))
    print()
    print("  【3】(II) 若走容斥展开，需要的模数水平 = θ(II) + 0.2")
    print("    已知：BV 对所有模数到 N^{0.5}；BFI 对 well-factorable 到 N^{4/7}=0.5714；")
    print("         Lichtman-Pascadi 到 N^{5/8}=0.625。")


def main():
    es = [int(x) for x in sys.argv[1:]] or [8]
    for e in es:
        run(10 ** e)


if __name__ == "__main__":
    main()
