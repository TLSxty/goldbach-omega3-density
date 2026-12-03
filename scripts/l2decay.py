# l2decay.py —— 决定性计算：正确主项 1/(ab) 下，Gamma 是否保持 O(1)？
#
# 判据（全部化成 |C| 的倍数）：
#   主项  M = sum_Q |C|/(ab)          -> 需要 M/|C| + 波动/|C| <= 0.30
#   波动  B = sqrt(#a * Gamma * M)    -> B/|C| ~ sqrt(#a * Gamma * (M/|C|) / |C|)
#   安全度 rho = B / (0.30|C| - M)    -> rho < 1 就够；我们想看 rho 是否随 N 递减
#
# 标度分析（若 Gamma ~ N^g, #a ~ N^0.3, |C| ~ N^0.9, M/|C| -> 常数）：
#   B/|C| ~ N^(0.15 + g/2 - 0.45) = N^(g/2 - 0.30)
#   故 g < 0.60 时 B/|C| -> 0，命题渐近变松（可以放心当目标）；
#      g = 0.60 时持平（临界）；
#      g > 0.60 时变紧（最终失效）。
#
# 用法：python l2decay.py 7 8 9 [10]

import numpy as np
import sys
from math import isqrt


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


def run(e, Nfixed=None):
    N = Nfixed if Nfixed is not None else 10 ** e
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
    B = float(np.sqrt(na * Gamma * M))
    rho = B / (0.30 * nC - M)

    print("N=%.0e  |C|=%-10d #Q=%-6d #a=%-4d" % (N, nC, len(A), na))
    print("   sumA/|C|   = %.6f" % (sumA / nC))
    print("   M/|C|      = %.6f     (sum 1/(ab))" % (M / nC))
    print("   (A-M)/|C|  = %+.6f" % ((sumA - M) / nC))
    print("   Gamma(ab)  = %.4f" % Gamma)
    print("   B/|C|      = %.6f" % (B / nC))
    print("   允许 0.30-M/|C| = %.6f" % (0.30 - M / nC))
    print("   rho        = %.4f     (<1 即成功)" % rho)
    print()
    return dict(N=N, nC=nC, nQ=len(A), na=na, M=M, sumA=sumA, Gamma=Gamma,
                B=B, rho=rho)


if __name__ == "__main__":
    exps = [int(x) for x in (sys.argv[1:] or ["7", "8"])]
    res = [run(e) for e in exps]
    print("=" * 88)
    print("  %-8s %-10s %-5s %-9s %-9s %-9s %-9s %-8s"
          % ("N", "|C|", "#a", "M/|C|", "sumA/|C|", "Gamma", "B/|C|", "rho"))
    for d in res:
        print("  %-8.0e %-10d %-5d %-9.6f %-9.6f %-9.4f %-9.6f %-8.4f"
              % (d["N"], d["nC"], d["na"], d["M"] / d["nC"],
                 d["sumA"] / d["nC"], d["Gamma"], d["B"] / d["nC"], d["rho"]))
    print()
    if len(res) >= 2:
        print("  标度指数（相邻尺度）")
        print("  %-20s %-8s %-10s %-10s %-8s" % ("区间", "#a", "Gamma", "M/|C|", "rho"))
        for i in range(1, len(res)):
            d0, d1 = res[i - 1], res[i]
            L = np.log(d1["N"] / d0["N"])
            print("  %-20s %-8.3f %-10.3f %-10.3f %-8.3f"
                  % ("%.0e->%.0e" % (d0["N"], d1["N"]),
                     np.log(d1["na"] / d0["na"]) / L,
                     np.log(d1["Gamma"] / d0["Gamma"]) / L,
                     np.log((d1["M"] / d1["nC"]) / (d0["M"] / d0["nC"])) / L,
                     np.log(d1["rho"] / d0["rho"]) / L))
        print()
        gs = [np.log(res[i]["Gamma"] / res[i - 1]["Gamma"])
              / np.log(res[i]["N"] / res[i - 1]["N"]) for i in range(1, len(res))]
        print("  Gamma 标度指数逐段: %s" % ", ".join("%.3f" % g for g in gs))
        print("  临界值 = 0.60；实测低于它 -> 渐近变松，可以当目标。")
    print()
    print("判据：rho<1 且 rho 随 N 递减  -> (L^2-a) 在正确主项下是『宽松』命题")
    print("      rho<1 但持平            -> 临界命题，需要真实的 L^2 估计")
    print("      rho>1                   -> 该路线被关门")
