# pbr_clean.py —— P-BR 的「干净版」：去掉 p <= N-Qb 的截断
#
# 观察：对 m = q1q2q3（q1<=q2<=q3），取 Q=q1q2, b=q2，则
#   p = N-m <= N-Q*b   （因 q3 >= q2）
#   Q*b^2 <= m < 2N/3  （因 q3 >= q2）
# 两条约束对真实的 Omega=3 元素【自动成立】，所以截断只删除虚假计数。
# 因此可以直接用不截断的
#   A'_Q = #{ m in C_N : Q | m }
# 得到更强（更大）但更干净的上界： P3 <= sum_Q A'_Q / |C|
#
# 这一步把 P-BR 变成纯粹的「整除计数」方差命题，便于和文献对齐。

import numpy as np
import sys
from math import isqrt, log


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    return np.nonzero(sieve(n))[0]


def sieve_on_range(a, b, sp):
    res = np.ones(b - a + 1, dtype=bool)
    for p in sp:
        p = int(p)
        if p * p > b:
            break
        st = (-a) % p
        if a + st == p:
            st += p
        if st <= b - a:
            res[st::p] = False
    if a <= 1:
        for i in range(max(0, 1 - a), min(2 - a, b - a + 1)):
            res[i] = False
    return res


I_CLOSED = 0.1823839212


def run(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1

    sp = primes_upto(isqrt(HI) + 1)
    pv = sieve_on_range(N - HI, N - LO, sp)[::-1]

    rough = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        st = (-LO) % p
        rough[st::p] = False

    Cm = pv & rough
    nC = int(Cm.sum())

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    aa = pp[(pp > z) & (pp <= Y)]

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
        for b in pp[(pp >= a) & (pp <= Bm)]:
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
    cs = np.sqrt(nq * sD2) / nC

    print("N=%-11d z=%-4d |C|=%-9d #Q=%d" % (N, z, nC, nq))
    print("  sumA'/|C|  = %.6f   (真值 P3=0.126270 应 <= 此值)" % (sA / nC))
    print("  sumE /|C|  = %.6f   (I = %.6f)" % (sE / nC, I_CLOSED))
    print("  sumD /|C|  = %.6f" % (sD / nC))
    print("  sum|D|/|C| = %.6f   (允许 %.6f, 占 %.1f%%)"
          % (sDabs / nC, allow, 100.0 * (sDabs / nC) / allow))
    print("  sumD^2     = %.2f    sumD2/sumE = %.4f" % (sD2, gm))
    print("  CS 界/|C|  = %.6f   (允许 %.6f, 占 %.1f%%)"
          % (cs, allow, 100.0 * cs / allow))
    print("  gamma_max  = %.2f    gamma_meas = %.4f   余量 %.1f x"
          % (gmax, gm, gmax / gm))
    print()


if __name__ == "__main__":
    print("I = %.10f   0.30 - I = %.10f" % (I_CLOSED, 0.30 - I_CLOSED))
    print()
    for e in (sys.argv[1:] or ["8", "9"]):
        run(10 ** int(e))
