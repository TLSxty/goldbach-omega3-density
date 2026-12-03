# -*- coding: utf-8 -*-
"""
l2pois2.py   条件方差（真正的 Poisson 检验）+ max(A/E) 的标度

上一版 l2pois.py 的缺陷：
  (a) Var(A) 按 E 分箱时被 E 本身的跨度主导（箱内 E 从 20 到 100，A ~ E），
      所以 Var/mean 给出 10-17 的假象；
  (b) Poisson 最大值公式写错（把概率又取了一次 -log）。

本脚本：
  (1) 条件方差：按 E_Q 分箱，统计 (A-E)^2/E 的均值 —— 这就是该箱的局部 Gamma。
      Poisson 为 1，我们的整体 Gamma=0.72 已经 < 1（亚 Poisson）。
  (2) 用 (A-E)/sqrt(E) 的分布（标准化残差）看尾部。
  (3) max(A/E) 随 #Q 的标度：把 Q 随机分成 k 份，看每份的 max(A/E)，
      检验是否按 sqrt(2 log n) 增长。

用法: python l2pois2.py 8
"""
import sys
import numpy as np
from math import isqrt, log, exp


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
    Qs = []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            Qs.append(a * int(b))
    Qs = np.array(sorted(Qs), dtype=np.int64)
    A = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        st = Q * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
    E = nC / Qs.astype(float)
    return dict(N=N, nC=nC, Qs=Qs, A=A, E=E)


def run(N):
    d = setup(N)
    nC, Qs, A, E = d["nC"], d["Qs"], d["A"], d["E"]
    D = A - E
    print("=" * 92)
    print("N=%.0e  |C|=%d  #Q=%d  整体 Gamma = sumD^2/sumE = %.4f"
          % (N, nC, len(Qs), (D * D).sum() / E.sum()))
    print()

    print("  【1】条件方差：按 E_Q 分箱的局部 Gamma = mean((A-E)^2 / E)")
    print("   %-18s %6s %10s %12s %12s %12s" %
          ("E 区间", "#Q", "sumE", "局部Gamma", "(A-E)/sqrtE 均值", "…标准差"))
    print("   " + "-" * 78)
    bins = [(0, 2), (2, 5), (5, 10), (10, 20), (20, 50), (50, 100),
            (100, 300), (300, 1e18)]
    for lo, hi in bins:
        m = (E >= lo) & (E < hi)
        if m.sum() < 3:
            continue
        zq = D[m] / np.sqrt(E[m])
        print("   [%-6.0f,%-11.0f) %6d %10.1f %12.4f %12.4f %12.4f"
              % (lo, hi if hi < 1e17 else 1e17, int(m.sum()), E[m].sum(),
                 (D[m] ** 2).sum() / E[m].sum(), zq.mean(), zq.std(ddof=1)))
    print()

    print("  【2】标准化残差 z = (A-E)/sqrt(E) 的分布")
    z = D / np.sqrt(E)
    print("     全体  mean=%.4f  std=%.4f  |z|>1: %.2f%%  |z|>2: %.2f%%  |z|>3: %.2f%%"
          % (z.mean(), z.std(ddof=1), 100 * np.mean(np.abs(z) > 1),
             100 * np.mean(np.abs(z) > 2), 100 * np.mean(np.abs(z) > 3)))
    print("     正态参照   |z|>1: 31.73%%  |z|>2: 4.55%%  |z|>3: 0.27%%")
    print()

    print("  【3】max(A/E) 的标度：把 #Q 随机分块，看子样本的 max")
    rng = np.random.default_rng(20261203)
    ratio = A / E
    print("     子样本大小       实际 max      sqrt(2 log n) 预期     比值")
    for k in (2, 4, 8, 16, 32, 64):
        n = len(Qs) // k
        idx = rng.permutation(len(Qs))[:n]
        mx = ratio[idx].max()
        pred = (2 * log(n)) ** 0.5
        print("     %8d %14.4f %20.4f %12.3f" % (n, mx, pred, mx / pred))
    print()
    print("  【判据】若局部 Gamma 全部 < 1 且 |z| 尾部显著薄于正态，")
    print("    则 A_Q 是【亚 Poisson】的：逐点 lambda 界仍不可行（max 由小 E 的噪声支配），")
    print("    但第二矩 Gamma=0.72 是稳健的结构性事实。")


def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    run(10 ** e)


if __name__ == "__main__":
    main()
