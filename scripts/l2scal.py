# l2scal.py —— 决定性判据：正确主项 1/(ab) 下 Gamma 与 rho 的跨尺度行为
#
# 报告的全部量都实测（无外推）。用法：
#   python l2scal.py 7 8 9
#   python l2scal.py --fixed          # 固定 1e8，换不同素因子结构的 N（稳健性）
#
# 判据链（04 文档 §十四）：
#   主项   M = sum_Q |C|/(ab)                 M/|C| 应趋于一个常数 < 0.30
#   波动   B = sqrt(#a * Gamma * M)           Gamma = sum_a S_a^2 / M
#   安全度 rho = B / (0.30|C| - M)            rho < 1 即 P3 得证
#   标度   B/|C| ~ N^(0.15 + g/2 - 0.45)      g = d log Gamma / d log N
#          g < 0.60 -> 渐近变松；g = 0.60 -> 临界；g > 0.60 -> 关门
#
# 关键：主项必须用 1/(ab) 而不是 1/phi(ab)，因为 m 是 z-粗糙数，
# a,b > z 时 a,b 对 m 不构成排除。用 phi 会人为制造 2-3% 的负偏，
# 使 Gamma 假性增长（§十三 的『临界』结论就是这样来的）。

import numpy as np
import sys
from math import isqrt
from functools import reduce


def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


def build_C(N, z):
    """C[i] = 1  <=>  N-(LO+i) 是素数 且  (LO+i) 是 z-粗糙。"""
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    C = np.ones(LEN, dtype=bool)
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    return C, LO, LEN


def bigfac(N, z):
    """N 的 > z 的素因子集合。"""
    t = N
    out = set()
    for p in primes_upto(isqrt(N) + 1):
        p = int(p)
        while t % p == 0:
            t //= p
            if p > z:
                out.add(p)
    if t > 1:
        out.add(t)
    return out


def measure(N, verbose=True):
    N = int(N)
    z = int(round(N ** 0.2))
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Nf = bigfac(N, z)

    A, E0, AA = [], [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            cnt = int(C[st::Q].sum()) if st < LEN else 0
            # a|N 或 b|N => N-abn 被该素数整除且远大于它 => 必为合数
            if (a in Nf) or (b in Nf):
                cnt = 0
            A.append(cnt)
            AA.append(a)
            E0.append(nC / float(Q))

    A = np.array(A, dtype=np.float64)
    E0 = np.array(E0, dtype=np.float64)
    AA = np.array(AA)
    uq, inv = np.unique(AA, return_inverse=True)
    na = len(uq)
    s = np.bincount(inv, weights=(A - E0), minlength=na)
    M = float(E0.sum())
    sumA = float(A.sum())
    Gamma = float((s ** 2).sum() / M)
    Bv = float(np.sqrt(na * Gamma * M))
    rho = Bv / (0.30 * nC - M)

    if verbose:
        print("N=%-11.0f |C|=%-11d #Q=%-7d #a=%-4d  Nf=%s"
              % (N, nC, len(A), na, sorted(Nf)))
        print("   M/|C|     = %.6f      sumA/|C| = %.6f   (A-M)/|C| = %+.6f"
              % (M / nC, sumA / nC, (sumA - M) / nC))
        print("   Gamma     = %.4f       B/|C| = %.6f   允许 = %.6f   rho = %.4f"
              % (Gamma, Bv / nC, 0.30 - M / nC, rho))
    return dict(N=N, nC=nC, nQ=len(A), na=na, M=M, sumA=sumA,
                Gamma=Gamma, B=Bv, rho=rho)


def report(res):
    print("=" * 92)
    print("  %-10s %-11s %-5s %-9s %-10s %-9s %-9s %-7s"
          % ("N", "|C|", "#a", "M/|C|", "sumA/|C|", "Gamma", "B/|C|", "rho"))
    for d in res:
        print("  %-10.0e %-11d %-5d %-9.6f %-10.6f %-9.4f %-9.6f %-7.4f"
              % (d["N"], d["nC"], d["na"], d["M"] / d["nC"],
                 d["sumA"] / d["nC"], d["Gamma"], d["B"] / d["nC"], d["rho"]))
    if len(res) >= 2:
        print()
        print("  标度指数（相邻尺度，log-log 斜率）")
        print("  %-22s %-8s %-9s %-9s %-8s %-9s"
              % ("区间", "#a", "Gamma", "M/|C|", "B/|C|", "rho"))
        for i in range(1, len(res)):
            d0, d1 = res[i - 1], res[i]
            L = np.log(d1["N"] / d0["N"])
            def sl(f):
                v0, v1 = f(d0), f(d1)
                if v0 <= 0 or v1 <= 0:
                    return float("nan")
                return np.log(v1 / v0) / L
            print("  %-22s %-8.3f %-9.3f %-9.3f %-8.3f %-9.3f"
                  % ("%.0e->%.0e" % (d0["N"], d1["N"]),
                     sl(lambda d: d["na"]), sl(lambda d: d["Gamma"]),
                     sl(lambda d: d["M"] / d["nC"]),
                     sl(lambda d: d["B"] / d["nC"]), sl(lambda d: d["rho"])))
        gs = [np.log(res[i]["Gamma"] / res[i - 1]["Gamma"])
              / np.log(res[i]["N"] / res[i - 1]["N"])
              for i in range(1, len(res))]
        print()
        print("  Gamma 标度指数逐段: %s" % ", ".join("%.3f" % g for g in gs))
        print("  临界值 0.60（因为 #a~N^0.30, |C|~N^0.89, M/|C|~const => B/|C|~N^(g/2-0.295)）")
        print("  实测低于 0.60 => B/|C| 递减 => P3 的界随 N 变宽松")
    print()
    print("判据：rho<1 且递减 -> (L^2-a) 是宽松命题（可以当目标）")
    print("      rho<1 但持平   -> 临界，需要真实 L^2 估计")
    print("      rho>1          -> 路线关门")


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--fixed" in args:
        # 固定量级 1e8，换素因子结构：光滑 / 两个大素因子 / 一个大素因子 / 素数×小素数
        cands = []
        base = 10 ** 8
        for d in (1, 3, 7, 11, 13):
            n = base - d
            if n % 2 == 0:
                n -= 1
            cands.append(n)
        cands += [2 * 49999991, 3 * 33333331, 49999999 * 2 + 2, 99999989 + 1]
        seen = set()
        res = []
        for n in cands:
            if n % 2 or n in seen or n < 10 ** 7:
                continue
            seen.add(n)
            res.append(measure(float(n)))
        report(res)
    else:
        exps = [int(x) for x in (args or ["7", "8"])]
        res = [measure(float(10 ** e)) for e in exps]
        report(res)
