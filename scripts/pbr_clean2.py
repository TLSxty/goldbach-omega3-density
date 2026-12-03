# pbr_clean2.py —— P-BR 干净版的第三尺度（N=1e10），内存精简实现
#
# 与 pbr_clean.py 等价的数学，但只用一个 bool 数组：
#   Cm[i] = 1  <=>  N-(LO+i) 是素数  且  LO+i 是 z-粗糙
# 两条条件都通过「划掉倍数」写进同一个数组，避免前缀和与额外副本。

import numpy as np
import sys
from math import isqrt

I_CLOSED = 0.1823839212


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return np.nonzero(s)[0].astype(np.int64)


def build_C(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1

    Cm = np.ones(LEN, dtype=bool)

    # (1) 划掉「N - m 是合数」：m = LO + i，N - m = N-LO-i
    base = N - LO
    sp = primes_upto(isqrt(HI) + 1)
    for p in sp:
        p = int(p)
        st = base % p
        v_at_st = base - st
        if v_at_st == p:
            st += p
        if st < LEN:
            Cm[st::p] = False

    # (2) 划掉「m 不是 z-粗糙」
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            Cm[st::p] = False

    return Cm, LO, HI, z


def run(N):
    Cm, LO, HI, z = build_C(N)
    nC = int(Cm.sum())
    print("N=%d  z=%d  |C|=%d" % (N, z, nC))
    sys.stdout.flush()

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    aa = pp[(pp > z) & (pp <= Y)]
    LEN = HI - LO + 1

    nq = 0
    sA = 0.0
    sE = 0.0
    sD = 0.0
    sD2 = 0.0
    sDabs = 0.0

    for a in aa:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        lo = int(np.searchsorted(pp, a))
        hi = int(np.searchsorted(pp, Bm, side='right'))
        for b in pp[lo:hi]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            if st >= LEN:
                continue
            A = int(Cm[st::Q].sum())
            E = nC / float((a - 1) * (b - 1))
            D = A - E
            nq += 1
            sA += A
            sE += E
            sD += D
            sD2 += D * D
            sDabs += abs(D)

    allow = 0.30 - I_CLOSED
    gmax = (allow ** 2) * nC / (nq * I_CLOSED)
    gm = sD2 / sE if sE else float('nan')
    cs = float(np.sqrt(nq * sD2)) / nC

    print("  #Q=%d" % nq)
    print("  sumA'/|C|  = %.6f" % (sA / nC))
    print("  sumE'/|C|  = %.6f   (I = %.6f)" % (sE / nC, I_CLOSED))
    print("  sumD'/|C|  = %.6f" % (sD / nC))
    print("  sum|D'|/|C|= %.6f   (允许 %.6f, 占 %.1f%%)"
          % (sDabs / nC, allow, 100.0 * (sDabs / nC) / allow))
    print("  sumD'^2    = %.2f    sumD'2/sumE' = %.4f" % (sD2, gm))
    print("  CS 界/|C|  = %.6f   (允许 %.6f, 占 %.1f%%)"
          % (cs, allow, 100.0 * cs / allow))
    print("  gamma_max  = %.2f    gamma_meas = %.4f   余量 %.1f x"
          % (gmax, gm, gmax / gm))


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["10"]):
        run(10 ** int(e))
