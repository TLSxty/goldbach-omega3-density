# l2alpha.py —— 决定性标度检验：T 依赖 alpha 还是依赖 N？
#
# 上一脚本发现：对全部 Q 都用免费上界（完全不用任何等差数列分布输入），
#     T(y) = (1/|C|) * Sum_{Q in S} #{c in [N/(3Q),2N/(3Q)] : c z-粗糙 且 N-Qc y-粗糙}
# 在 N=1e8, y=200 时 T = 0.2882 <= 0.30，已经够用。
#
# 但启发式给出 T(y) ~ e^{-gamma} * (ln N / ln y) * Sum_Q (1/Q)。
# 取 y = N^alpha，则 T ~ 0.1022/alpha，与 N 无关。
# 本脚本就是验证这一点：固定 alpha 网格，在多个 N 上算 T，看是否稳定。
#
# 关键：若 T(alpha) 只依赖 alpha，则这是一个纯筛法命题，不需要 BV/BFI/Maynard/Pascadi。
#
# 用法：python l2alpha.py 8 9

import numpy as np
import sys
from math import isqrt, log

TARGET = 0.30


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
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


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


def setup(N):
    N = int(N)
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    Nf = bigfac(N, z)
    C = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    nC = int(C.sum())
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Qs = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            Qs.append(a * int(b))
    return dict(N=N, z=z, LO=LO, HI=HI, LEN=LEN, sp=sp, Nf=Nf, C=C, nC=nC,
                Q=np.array(Qs, dtype=np.int64))


def run(N, alphas):
    d = setup(N)
    N, z, LO, LEN, sp, nC = d['N'], d['z'], d['LO'], d['LEN'], d['sp'], d['nC']
    Qs = d['Q']
    nQ = len(Qs)
    base = N - LO
    lnN = log(N)
    sumInvQ = float((1.0 / Qs.astype(np.float64)).sum())

    # 预存每个 Q 的起始偏移，避免重复取模
    offs = [(-LO) % int(q) for q in Qs]

    def T_of(y):
        """返回 (T, 按 Q 求和, 按 m 加权)"""
        s = np.ones(LEN, dtype=bool)
        for p in sp[sp <= z]:
            p = int(p)
            st = (-LO) % p
            if st < LEN:
                s[st::p] = False
        for p in sp[sp <= y]:
            p = int(p)
            st = base % p
            if base - st == p:
                st += p
            if st < LEN:
                s[st::p] = False
        tot = 0
        for i in range(nQ):
            q = int(Qs[i])
            st = offs[i]
            if st < LEN:
                tot += int(s[st::q].sum())
        return tot / nC, s

    print("=" * 100)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  lnN=%.2f  Sum1/Q=%.5f"
          % (N, z, nC, nQ, lnN, sumInvQ))
    print("  预测 T(alpha) ~ e^-gamma*Sum1/Q/alpha = %.4f/alpha" % (0.5615 * sumInvQ))
    print()
    print("  %-7s %-10s %-10s %-10s %-9s %-9s" %
          ("alpha", "y=N^alpha", "T", "0.30-T", "0.1022/a", "T*a"))
    out = {}
    for a in alphas:
        y = max(int(round(N ** a)), z + 1)
        T, s = T_of(y)
        pred = 0.5615 * sumInvQ / a
        mark = "  <== OK" if T <= TARGET else ""
        print("  %-7.3f %-10d %-10.5f %-10.5f %-9.4f %-9.5f%s"
              % (a, y, T, TARGET - T, pred, T * a, mark))
        out[a] = (y, T)
        del s
    print()
    return out


if __name__ == "__main__":
    alphas = [0.22, 0.25, 0.28, 0.30, 0.32, 0.35, 0.38, 0.40, 0.42, 0.45, 0.48]
    res = {}
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        res[e] = run(10 ** e, alphas)
    if len(res) > 1:
        print("=" * 100)
        print("  跨尺度对照（列 = 10^e）：T(alpha)")
        hdr = "  %-7s" % "alpha"
        for e in res:
            hdr += " %-10s" % ("1e%d" % e)
        hdr += " %-10s" % "T*a 均值"
        print(hdr)
        for a in alphas:
            line = "  %-7.3f" % a
            vals = []
            for e in res:
                t = res[e][a][1]
                line += " %-10.5f" % t
                vals.append(t)
            line += " %-10.5f" % (sum(vals) / len(vals) * a)
            print(line)
        print()
