# pbr_elem.py —— 把 P-BR 的分子写成「C 上的初等除子求和」
#
# 目标恒等式（全部是初等的，不含任何 AP 定理）：
#
#   A_Q = #{m in C : Q | m}                          （pair 计数）
#   E_Q = nC / phi(Q)                                 （期望）
#   h(m) = sum_{Q in QQ, Q|m} 1/phi(Q)                （m 上的除子权重）
#
#   (1)  sum_Q A_Q E_Q  =  nC * sum_{m in C} h(m)
#       证明：左边 = nC * sum_Q (1/phi(Q)) * sum_{m in C} 1_{Q|m}
#                  = nC * sum_{m in C} sum_{Q|m} 1/phi(Q) = 右边
#
#   (2)  sum_Q E_Q^2   =  nC^2 * sum_Q 1/phi(Q)^2      （纯常数）
#
#   (3)  sum_Q (A_Q - E_Q)^2 = sum_Q A_Q^2 - 2 nC sum_{m in C} h(m) + nC^2 sum_Q 1/phi(Q)^2
#
# 而 sum_Q A_Q^2 = sum_{m,m'} N(gcd(m,m'))，N(g)=#{Q: Q|g}  （gcdsum.py 已验证）
#
# 所以整个 P-BR 分子 = 「C 上的两两 gcd 计数」−「C 上的除子权重和」+「纯常数」。
# 三项都是初等对象。本脚本逐项核对 (1)(2)(3)。
#
# 用法：python pbr_elem.py 8

import numpy as np
import sys
from math import isqrt

I_CONST = 0.182383921175296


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


def build_C(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    Cm = np.ones(LEN, dtype=bool)
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            Cm[st::p] = False
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            Cm[st::p] = False
    return z, LO, HI, Cm, int(Cm.sum())


def run(N):
    z, LO, HI, C, nC = build_C(N)
    LEN = HI - LO + 1
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    hm = np.zeros(LEN, dtype=np.float64)      # h(m) 累加器
    sA = 0
    sE = 0.0
    sE2 = 0.0
    sA2 = 0
    sAE = 0.0
    nQ = 0
    for a in pp[(pp > z) & (pp <= Y)]:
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
            cnt = int(C[st::Q].sum())
            nQ += 1
            phi = a * (a - 1) if a == b else (a - 1) * (b - 1)
            E = nC / float(phi)
            sA += cnt
            sE += E
            sE2 += E * E
            sA2 += cnt * cnt
            sAE += cnt * E
            hm[st::Q] += 1.0 / phi

    sh = float(hm[C].sum())
    print("  #Q=%d" % nQ)
    print("  sumA=%.0f  sumE=%.4f  sumA2=%.6e  sumAE=%.6e  sumE2=%.6e"
          % (sA, sE, sA2, sAE, sE2))
    print()
    print("  --- 恒等式 (1): sum_Q A_Q E_Q  vs  nC * sum_{m in C} h(m) ---")
    print("    sumAE      = %.8e" % sAE)
    print("    nC*sum h   = %.8e" % (nC * sh))
    print("    相对差     = %.3e" % ((nC * sh - sAE) / sAE))
    print()
    print("  --- 恒等式 (2): sum_Q E_Q^2  vs  nC^2 * sum_Q 1/phi(Q)^2 ---")
    sphi2 = 0.0
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            phi = a * (a - 1) if a == b else (a - 1) * (b - 1)
            sphi2 += 1.0 / (float(phi) ** 2)
    print("    sumE2      = %.8e" % sE2)
    print("    nC^2*sum1/phi^2 = %.8e" % (nC * nC * sphi2))
    print("    相对差     = %.3e" % ((nC * nC * sphi2 - sE2) / sE2))
    print()
    print("  --- 恒等式 (3): sumD^2 的三种算法 ---")
    d_direct = sA2 - 2.0 * sAE + sE2
    d_elem = sA2 - 2.0 * nC * sh + nC * nC * sphi2
    print("    由 (sumA2, sumAE, sumE2)  = %.8e" % d_direct)
    print("    由 (sumA2, nC*sumh, 常数) = %.8e" % d_elem)
    print("    相对差                    = %.3e" % ((d_elem - d_direct) / d_direct))
    print()
    print("  --- 归一化：把三项各自除以 |C|^2，看谁大谁小 ---")
    nC2 = float(nC) * float(nC)
    print("    sumA2/|C|^2        = %.6e" % (sA2 / nC2))
    print("    2*nC*sumh/|C|^2    = %.6e" % (2.0 * nC * sh / nC2))
    print("    nC^2*sum1/phi^2/|C|^2 = %.6e" % (nC * nC * sphi2 / nC2))
    print("    sumD2/|C|^2        = %.6e" % (d_direct / nC2))
    print()
    print("  --- 相对抵消强度：sumD2 / sumA2 ---")
    print("    sumD2/sumA2 = %.6f" % (d_direct / sA2))
    print("    sumD2/sE2   = %.6f   (= gamma * sumE / sumE2)" % (d_direct / sE2))


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        args = ["8"]
    for e in args:
        run(10 ** int(e))
