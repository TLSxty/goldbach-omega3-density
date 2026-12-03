# pbr_final.py —— P-BR 的最终形式：主项用解析极限，偏差用第二矩
#
# 主项：S0(N) = sum_{z<a<=b, a,b 素, ab^2<2N/3} 1/((a-1)(b-1))  ->  I
#       I = Li2(1/5) - Li2(1/3) + (1/2) ln(4/15) ln(3/5) = 0.18238392...
#
# 偏差：D_Q = A_Q - E_Q,  A_Q = #{p in C_N : p <= N-Qb, p = N mod Q}
#       P3 <= sum_Q A_Q <= I|C| + sum_Q |D_Q| <= I|C| + sqrt(#Q * sum_Q D_Q^2)
#       需要 sum_Q D_Q^2 <= gamma * sum_Q E_Q
#       =>  gamma_max = (0.30-I)^2 * |C|^2 / (#Q * I * |C|)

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


def Li2(x):
    s = 0.0
    t = x
    n = 1
    while n < 200000:
        term = t / (n * n)
        s += term
        if abs(term) < 1e-18:
            break
        n += 1
        t *= x
    return s


def I_closed():
    return Li2(0.2) - Li2(1.0 / 3.0) + 0.5 * log(4.0 / 15.0) * log(3.0 / 5.0)


def budget(N):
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
    pref = np.zeros(LEN + 1, dtype=np.int64)
    np.cumsum(Cm, out=pref[1:])

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    aa = pp[(pp > z) & (pp <= Y)]

    nq = 0
    sumE = 0.0
    sumD = 0.0
    sumDabs = 0.0
    sumD2 = 0.0

    for a in aa:
        a = int(a)
        B = int((2.0 * N / (3.0 * a)) ** 0.5)
        if B < a:
            continue
        for b in pp[(pp >= a) & (pp <= B)]:
            b = int(b)
            Q = a * b
            i0 = Q * b - LO
            if i0 >= LEN:
                continue
            if i0 < 0:
                i0 = 0
            mcnt = int(pref[LEN] - pref[i0])
            if mcnt <= 0:
                continue
            phi = (a - 1) * (b - 1)
            E = mcnt / float(phi)
            st = (-LO) % Q
            istart = i0 + ((st - i0) % Q)
            if istart >= LEN:
                continue
            cnt = int(Cm[np.arange(istart, LEN, Q)].sum())
            D = cnt - E
            nq += 1
            sumE += E
            sumD += D
            sumDabs += abs(D)
            sumD2 += D * D

    I = I_closed()
    allow = 0.30 - I
    # gamma_max: sqrt(nq * gamma * I * nC) <= allow * nC
    gmax = (allow ** 2) * nC / (nq * I) if nq else float('nan')
    gmeas = sumD2 / sumE if sumE else float('nan')

    print("N=%-12d z=%-5d |C|=%-9d #Q=%d" % (N, z, nC, nq))
    print("  SumE   /|C| = %.6f   (I = %.6f)" % (sumE / nC, I))
    print("  SumD   /|C| = %.6f" % (sumD / nC))
    print("  Sum|D| /|C| = %.6f   (允许 %.6f, 占 %.1f%%)"
          % (sumDabs / nC, allow, 100.0 * (sumDabs / nC) / allow))
    print("  SumD2        = %.2f   SumD2/SumE = %.4f" % (sumD2, gmeas))
    print("  CS 界        = %.6f  (允许 %.6f, 占 %.1f%%)"
          % (np.sqrt(nq * sumD2) / nC, allow,
             100.0 * np.sqrt(nq * sumD2) / nC / allow))
    print("  gamma_max    = %.2f      gamma_meas = %.4f   余量 %.1f x"
          % (gmax, gmeas, gmax / gmeas))
    print()


if __name__ == "__main__":
    I = I_closed()
    print("I = Li2(1/5) - Li2(1/3) + 0.5 ln(4/15) ln(3/5) = %.10f" % I)
    print("允许的总偏差 = 0.30 - I = %.10f" % (0.30 - I))
    print()
    for e in (sys.argv[1:] or ["8", "9"]):
        budget(10 ** int(e))
