# l2hyb.py —— 混合方案 + 三尺度 + 损失容忍度
#
# 结论要验证的三件事：
#  (1) 纯免费方案：T_pure(alpha) 是否满足 T*alpha ~ const（第三尺度 1e7）
#  (2) 混合方案：小 Q 用已证的分布定理（BV，theta=1/2），大 Q 用免费界
#      T_hyb = Sum_{Q<=sqrt(N)} |C|/Q + Sum_{Q>sqrt(N)} F_Q(N^alpha)
#      这个更有价值，因为头部是【可证明】的（Bourgain-Vinogradov 水平 1/2）
#  (3) 每个方案的"损失容忍度" = 0.30 / T，即实际证明允许多大的 Selberg 型损失
#
# 用法：python l2hyb.py 7 8 9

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
    Qs, Qa, Qb = [], [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Qs.append(a * b)
            Qa.append(a)
            Qb.append(b)
    Q = np.array(Qs, dtype=np.int64)
    zero = np.array([(Qa[i] in Nf) or (Qb[i] in Nf) for i in range(len(Qs))], dtype=bool)
    return dict(N=N, z=z, LO=LO, HI=HI, LEN=LEN, sp=sp, C=C, nC=nC, Q=Q, zero=zero)


def run(N, alphas):
    d = setup(N)
    N, z, LO, LEN, sp, nC, Q, zero = (d['N'], d['z'], d['LO'], d['LEN'],
                                      d['sp'], d['nC'], d['Q'], d['zero'])
    nQ = len(Q)
    base = N - LO
    offs = [(-LO) % int(q) for q in Q]
    Qf = Q.astype(np.float64)
    # 已证头部的 Sum 1/Q（Q <= sqrt(N)，且非零行）
    h = (Q <= isqrt(N)) & (~zero)
    head = float((nC / Qf[h]).sum()) / nC
    tailQ = ~(Q <= isqrt(N))

    print("=" * 104)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Qmax=%d  零行=%d"
          % (N, z, nC, nQ, int(Q.max()), int(zero.sum())))
    print("  已证头部 (Q<=sqrtN, BV 水平 1/2): Sum E/|C| = %.6f   含 %d 个 Q"
          % (head, int(h.sum())))
    print()
    print("  %-6s %-8s %-9s %-9s %-9s %-9s %-8s" %
          ("alpha", "y", "T_pure", "T*alpha", "T_hyb", "hyb*alpha", "容忍度"))
    res = {}
    for a in alphas:
        y = max(int(round(N ** a)), z + 1)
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
        tot_tail = 0
        for i in range(nQ):
            if zero[i]:
                continue
            q = int(Q[i])
            st = offs[i]
            if st < LEN:
                cnt = int(s[st::q].sum())
                tot += cnt
                if tailQ[i]:
                    tot_tail += cnt
        T = tot / nC
        Th = head + tot_tail / nC
        res[a] = (T, Th)
        print("  %-6.3f %-8d %-9.5f %-9.5f %-9.5f %-9.5f %-8.3f"
              % (a, y, T, T * a, Th, Th * a, TARGET / T))
        del s
    print()
    return res


if __name__ == "__main__":
    alphas = [0.24, 0.26, 0.28, 0.30, 0.34, 0.38, 0.42]
    out = {}
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        out[e] = run(10 ** e, alphas)
    if len(out) > 1:
        print("=" * 104)
        print("  跨尺度汇总：T_hyb(alpha)")
        hdr = "  %-6s" % "alpha"
        for e in out:
            hdr += " %-10s" % ("1e%d" % e)
        hdr += " %-10s %-10s" % ("hyb*a 均", "最坏 T")
        print(hdr)
        for a in alphas:
            line = "  %-6.3f" % a
            vs = []
            hs = []
            for e in out:
                T, Th = out[e][a]
                line += " %-10.5f" % Th
                hs.append(Th * a)
                vs.append(Th)
            line += " %-10.5f %-10.5f" % (sum(hs) / len(hs), max(vs))
            print(line)
        print()
