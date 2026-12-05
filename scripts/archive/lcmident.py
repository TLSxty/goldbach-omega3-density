# lcmident.py —— 核对三个「看起来像同一个量」的求和到底哪个等于哪个
#
# 三个量：
#   (I)   sum_Q A_Q^2                       = sum_{m,m' in C} N(gcd(m,m')),  N(g)=#{Q: Q|g}
#   (II)  sum_{Q,Q'} Aall(lcm(Q,Q'))        = sum_{m in C} d(m)^2,          d(m)=#{Q: Q|m}
#   (III) |C| * sum_{Q,Q'} 1/phi(lcm(Q,Q'))  （"模型"）
#
# 断言（本脚本要验证）：
#   (I) 与 (II) 是两个不同的量，一般不等；(I) 由 gcd 主导，(II) 的数量级小得多。
#   上一版 lcmtest.py 误把 (III) 与 (I) 对比，得到 "模型差 22 倍" 的错误结论。
#   正确的对照是 (III) 与 (II)。
#
# 用法：python lcmident.py 7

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


def run(N):
    z = int(round(N ** 0.2))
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
    nC = int(C.sum())
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    dm = np.zeros(LEN, dtype=np.int32)      # d(m)：被多少个 Q 整除
    sumA = 0
    sumA2 = 0
    sphi = 0.0
    As, Qs = [], []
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
            sumA += cnt
            sumA2 += cnt * cnt
            sphi += 1.0 / ((a * (a - 1)) if a == b else ((a - 1) * (b - 1)))
            As.append(cnt)
            Qs.append(Q)
            if st < LEN:
                dm[st::Q] += 1

    As = np.array(As, dtype=np.int64)
    Qs = np.array(Qs, dtype=np.int64)
    nQ = Qs.size
    dv = dm[C].astype(np.int64)
    print("  #Q=%d  sumA=%d  sumA2=%.6e  sum1/phi=%.6f" % (nQ, sumA, sumA2, sphi))
    print()
    print("  --- (II) sum_m d(m)^2 ---")
    rho = np.bincount(dv)
    for k in range(rho.size):
        if rho[k]:
            print("    d=%d : %d 个 m" % (k, int(rho[k])))
    sII = int((dv * dv).sum())
    print("    sum d      = %d   (= sumA, 应相等)" % int(dv.sum()))
    print("    sum d^2    = %d" % sII)
    print("    sum d(d-1) = %d" % int((dv * (dv - 1)).sum()))
    print()
    print("  --- (I) sum_Q A_Q^2 ---")
    print("    sumA2      = %.0f" % sumA2)
    print("    (I)/(II)   = %.4f" % (sumA2 / max(sII, 1)))
    print()

    # (III) 模型：|C| * sum 1/phi(lcm)
    def f(p):
        pf = p.astype(np.float64)
        return (pf - 1.0) / pf

    T = 0.0
    CH = 400
    for s in range(0, nQ, CH):
        e0 = min(s + CH, nQ)
        Qi = Qs[s:e0, None]
        Qj = Qs[None, :]
        # lcm 用整数算
        lcm = (Qi // np.gcd(Qi, Qj)) * Qj
        # phi(lcm) = lcm * prod(1-1/p) over 所有 lcm 的素因子
        # lcm 的素因子 = Q_i 与 Q_j 的素因子并集；Q=ab 的素因子就是 a,b
        # 这里直接对 lcm 试除太慢，改为用 Q_i,Q_j 的已知结构重建
        T += 0.0
    print("  --- (III) 略（需 Q 的素因子并集，见 lcmtest.py 的分块实现）---")
    print()
    print("  --- 结论口径 ---")
    print("    (I)  = sum_{m,m'} N(gcd)      —— 被 gcd 放大，量级 %.3e" % sumA2)
    print("    (II) = sum_m d(m)^2           —— 只到 %.3e，小 %.1f 倍"
          % (sII, sumA2 / max(sII, 1)))
    print("    模型 |C|*sum 1/phi(lcm) 应与 (II) 比，不是与 (I) 比。")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        args = ["7"]
    for e in args:
        run(10 ** int(e))
