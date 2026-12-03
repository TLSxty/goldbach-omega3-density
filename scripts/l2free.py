# l2free.py —— 决定性检验：尾段用"免费上界"、头段用真 AP 定理，能否闭合？
#
# 结构：
#   Σ_{Q∈𝓠} A_Q  =  Σ_{Q ≤ N^θ} A_Q  +  Σ_{Q > N^θ} A_Q
# 头段：用真 AP 定理（BV/BFI/Maynard/Pascadi 的水平 θ），可换成主项 Σ E_Q 加小误差。
# 尾段：不用任何 AP。只用一条硬事实：
#         m = N - p 是 z-粗糙数，Q | m  ⟹  m = Q·c 且 c 也是 z-粗糙数。
#       所以  A_Q ≤ #{c ∈ [N/(3Q), 2N/(3Q)] : c 是 z-粗糙数}   ← 完全不看 N-m 是素数
#
# 判据：
#   若  Σ_{Q≤N^θ} E_Q  +  Σ_{Q>N^θ} A_Q^free  ≤  0.30·|C|
#   则 P3 ≤ 3/10 在"θ 水平 AP 定理"下成立。
#
# 注意 |C| 在这里取真实值（素数计数），但公式两边都能数值算出来。
#
# 用法：python l2free.py 8 9

import numpy as np
import sys
from math import isqrt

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


def run(N):
    N = int(N)
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    base = N - LO
    sp = primes_upto(isqrt(HI) + 1)

    # 真实 C（m z-粗糙 且 N-m 素数）
    C = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    nC = int(C.sum())
    Nf = bigfac(N, z)

    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    Qs, A, E = [], [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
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
                e = 0.0
            else:
                e = nC / float(Q)
            Qs.append(Q)
            A.append(cnt)
            E.append(e)

    Qs = np.array(Qs, dtype=np.float64)
    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)

    # ---- 免费尾界：预计算 z-粗糙指示 ----
    CMAX = int(2 * N // (3 * int(Qs.min()))) + 2
    rgh = np.ones(CMAX + 1, dtype=bool)
    rgh[0] = False
    for p in primes_upto(z):
        p = int(p)
        rgh[p::p] = False
        # 注意：1 是 z-粗糙的，这里保持 True
    rgh[0] = False
    # 前缀和便于区间计数
    rpre = np.concatenate(([0], np.cumsum(rgh.astype(np.int64))))

    def rough_count(lo, hi):
        if hi < lo:
            return 0
        lo = max(lo, 1)
        hi = min(hi, CMAX)
        if hi < lo:
            return 0
        return int(rpre[hi] - rpre[lo - 1])

    print("=" * 112)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d" % (N, z, nC, len(Qs)))
    print()
    print("  %-9s %-8s %-11s %-11s %-11s %-11s %-9s %-8s"
          % ("theta", "#Q(头)", "ΣE(头)/|C|", "ΣA(头)/|C|", "ΣA^free(尾)", "合计/|C|", "余量", "判定"))
    cands = [0.50, 0.55, 0.575, 0.60, 0.625, 0.65, 0.70]
    for th in cands:
        X = N ** th
        h = Qs <= X
        t = ~h
        sE_h = E[h].sum()
        sA_h = A[h].sum()
        # 尾段免费界
        free = 0
        for Q in Qs[t]:
            free += rough_count(int(N // (3 * Q)) + 1, int(2 * N // (3 * Q)))
        tot = sA_h + free
        slack = TARGET * nC - tot
        ok = "可行" if slack >= 0 else "差 %.1f%%" % (100 * (-slack) / (TARGET * nC))
        print("  %-9.3f %-8d %-11.6f %-11.6f %-11d %-11.6f %-9.1f %-8s"
              % (th, int(h.sum()), sE_h / nC, sA_h / nC, free, tot / nC,
                 slack / nC, ok))
    print()
    print("  说明：ΣA(头)/|C| 用的是真实值（不是主项）。若真实值已超，则 AP 再强也没用。")
    print("        ΣE(头)/|C| 是头段主项；用真 AP 定理时 ΣA(头) 应≈这个值。")
    print()
    print("  |C| 全量 ΣA/|C| = %.6f ; 门槛 %.2f ; 真值余量 %.4f"
          % (A.sum() / nC, TARGET, TARGET - A.sum() / nC))
    print()


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        run(10 ** e)
