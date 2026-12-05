# -*- coding: utf-8 -*-
"""
l2conc2.py   SigmaD^2 的贡献集中度诊断

问：SigmaD^2 是由哪些 Q 贡献的？它们的 A/E 是多少？
若少数几个 Q 贡献了绝大部分，则可对它们单独处理，其余用 A<=cE（c 更小）。

输出：
  (1) 按 D^2 降序排列，累计 50% / 80% / 90% / 95% / 99% 需要多少个 Q，它们各自 A/E 的范围
  (2) 分档统计：A/E 落在 [0,0.5) [0.5,1) [1,1.5) [1.5,2) [2,2.5) [2.5,inf)
      每档的 #Q、sum E^2、sum D^2、sum (A-E)^2 占比
  (3) 使 sum_{A<=cE} D^2 <= budget 的 c（只对 A<=cE 的 Q 用平凡界，其余忽略不计）
      注意：这只在下界意义上有用（忽略了超额 Q 的贡献），真正要看的是
      "若对全部 Q 用 A<=cE，需要的 c" —— 这就是 c_need

用法: python l2conc2.py 8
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
    return dict(N=N, z=z, nC=nC, Qs=Qs, A=A, E=E, LO=LO, HI=HI)


def run(N):
    d = setup(N)
    nC, Qs, A, E = d["nC"], d["Qs"], d["A"], d["E"]
    D2 = (A - E) ** 2
    sD2 = D2.sum()
    sE2 = (E * E).sum()
    Allowed = (0.30 * nC - E.sum()) ** 2 / len(Qs)

    print("=" * 92)
    print("N=%.0e  |C|=%d  #Q=%d" % (N, nC, len(Qs)))
    print("  sumD^2/|C|=%.6f  Allowed/|C|=%.6f  => 允许的 max(A-E)^2 倍数 = %.4f"
          % (sD2 / nC, Allowed / nC, Allowed / sD2))
    print()

    # (1) 集中度
    order = np.argsort(-D2)
    cum = np.cumsum(D2[order]) / sD2
    print("  【1】SigmaD^2 的集中度（按 D^2 降序）")
    for frac in (0.50, 0.80, 0.90, 0.95, 0.99):
        k = int(np.searchsorted(cum, frac)) + 1
        sub = order[:k]
        print("    前 %5d 个 Q（占 %.2f%%）累计 %4.0f%% 的 sumD^2 ；"
              "其 A/E 最小 %.3f 最大 %.3f ；Q 从 %d 到 %d"
              % (k, 100.0 * k / len(Qs), 100 * frac,
                 (A[sub] / E[sub]).min(), (A[sub] / E[sub]).max(),
                 Qs[sub].min(), Qs[sub].max()))
    print()

    # (2) 分档
    ratio = A / E
    bins = [(0.0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 1e9)]
    print("  【2】按 A/E 分档")
    print("     %-12s %6s %12s %12s %10s" % ("A/E 区间", "#Q", "sumE^2/|C|", "sumD^2/|C|", "占 sumD^2"))
    print("     " + "-" * 58)
    for lo, hi in bins:
        m = (ratio >= lo) & (ratio < hi)
        if m.sum() == 0:
            continue
        print("     [%.1f,%.1f)     %6d %12.4f %12.6f %9.2f%%"
              % (lo, hi if hi < 1e8 else 99, int(m.sum()),
                 (E[m] ** 2).sum() / nC, D2[m].sum() / nC,
                 100 * D2[m].sum() / sD2))
    print()

    # (3) 需要的 c
    print("  【3】若对 sumE^2 全体使用 (max(A/E)-1)^2 作为上界")
    lam = float(ratio.max())
    print("     max A/E = %.4f  =>  (lam-1)^2 * sumE^2 / |C| = %.4f   (Allowed/|C|=%.4f)"
          % (lam, (lam - 1) ** 2 * sE2 / nC, Allowed / nC))
    # 需要的 lam
    need = 1.0 + (Allowed / sE2) ** 0.5
    print("     反解：需 max A/E <= 1 + sqrt(Allowed/sumE^2) = %.4f" % need)
    print("     差值：实测 %.4f vs 需要 %.4f  =>  %s"
          % (lam, need, "PASS" if lam <= need else "FAIL（差 %.2f%%）"
             % (100 * (lam / need - 1))))
    print()
    print("  【4】分级方案：只用前 K 个最坏的 Q 需要额外处理")
    print("     K    剩余(若这K个按真实D^2计) / |C|    占 Allowed")
    for K in (1, 3, 5, 10, 18, 30, 50, 100):
        sub = order[:K]
        rest_max = np.delete(np.arange(len(Qs)), sub)
        lamr = float(ratio[rest_max].max())
        val = D2[sub].sum() + max(0.0, lamr - 1.0) ** 2 * (E[rest_max] ** 2).sum()
        print("     %4d  %12.6f  %14.2f%%   (其余 max A/E=%.4f)"
              % (K, val / nC, 100 * val / nC / (Allowed / nC), lamr))


def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    run(10 ** e)


if __name__ == "__main__":
    main()
