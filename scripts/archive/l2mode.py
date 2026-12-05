# l2mode.py —— 对账：两套算法算同一个 Σ_Q F_Q(y)，必须相等
#
#   算法A（逐 Q 扫 c 区间）  : 对每个 Q 建 c-区间，筛掉 p<=z 与 z<p<=y 的两类剩余类
#   算法B（一遍扫 m 加权）   : Σ_Q F_Q(y) = Σ_{m∈M(y)} d(m),  d(m)=#{Q∈S: Q|m}
#                              M(y) = { m∈[LO,HI] : m z-粗糙, N-m y-粗糙 }
#
# 同时输出 |M(y)|/|C|、Σ 1/Q、以及乘性启发式比值
#       R(y) = Σ_Q F_Q(y) / ( (Σ_Q 1/Q) · |M(y)| )
# 若 R≈1，则免费尾界可以写成「显式常数 × 一个粗糙数计数 |M(y)|」—— 完全不需要 AP。
#
# 用法: python l2mode.py 8

import numpy as np
import sys
from math import log


def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]: s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    if n < 2: return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def setup(N):
    N = int(N); z = int(round(N ** 0.2))
    LO = N // 3 + 1; HI = 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, dtype=bool); rghv[0] = False
    for p in primes_upto(z): rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    nC = int((rghv[mv] & isp[N - mv]).sum())
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    tri = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            tri.append((a, int(b)))
    tri.sort(key=lambda t: t[0] * t[1])
    As = np.array([a for a, b in tri], dtype=np.int64)
    Bs = np.array([b for a, b in tri], dtype=np.int64)
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, rghv=rghv, mv=mv,
                As=As, Bs=Bs, Qs=As * Bs)


def F_exact_perQ(d, y):
    """算法A：逐 Q 精确计数 F_Q(y)"""
    N, LO, HI, z, Qs = d['N'], d['LO'], d['HI'], d['z'], d['Qs']
    pz = [int(p) for p in primes_upto(z)]
    py = [int(p) for p in primes_upto(int(y)) if int(p) > z]
    out = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        c1 = (LO + Q - 1) // Q; c2 = HI // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        ok = np.ones(X, dtype=bool)
        for p in pz:                       # c 必须 z-粗糙
            st = (-c1) % p
            if st < X: ok[st::p] = False
        for p in pz:                       # N-Qc 不能被 p<=z 整除
            if Q % p == 0:
                continue
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
        for p in py:                       # N-Qc 不能被 z<p<=y 整除
            if Q % p == 0: continue
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
        out[i] = int(ok.sum())
    return out


def M_rough(d, y):
    """M(y) = { m in [LO,HI] : m z-粗糙, N-m y-粗糙 }（值索引 LO..HI）
    ★ y-粗糙 必须【包含】p<=z 的素数：N-m 若有 p<=z 的因子同样不是素数。"""
    N, LO, HI, z = d['N'], d['LO'], d['HI'], d['z']
    ok = d['rghv'][d['mv']].copy()
    for p in primes_upto(int(y)):        # 全部 p<=y，不再跳过 p<=z
        p = int(p)
        r = N % p
        st = ((LO - r + p - 1) // p) * p + r
        if st > HI: continue
        ok[st - LO::p] = False
    return ok


def dcount(d, Qs_sub):
    dm = np.zeros(d['HI'] - d['LO'] + 1, dtype=np.int32)
    for Q in Qs_sub:
        Q = int(Q)
        st = ((d['LO'] + Q - 1) // Q) * Q
        if st > d['HI']: continue
        dm[st - d['LO']::Q] += 1
    return dm


def run(N):
    d = setup(N)
    nC = d['nC']; Qs = d['Qs']
    lN = log(N)
    S1Q = float((1.0 / Qs).sum())
    print("=" * 96)
    print("N=%.0e z=%d |C|=%d #Q=%d  Σ1/Q=%.6f" % (N, d['z'], nC, len(Qs), S1Q))
    print()
    print("  %-9s %-9s %-11s %-11s %-11s %-9s %-8s"
          % ("y", "|M(y)|", "|M|/|C|", "A:ΣF/|C|", "B:Σd/|C|", "对账差", "R"))
    for y in [d['z'] + 1, 60, 100, 144, 300, 1000, 3981, 20000]:
        if y <= d['z']: continue
        M = M_rough(d, y)
        nA = int(M.sum())
        FA = int(F_exact_perQ(d, y).sum())
        FB = int((dcount(d, Qs) * M).sum())
        R = FA / (S1Q * nA) if nA else 0.0
        print("  %-9d %-9d %-11.4f %-11.6f %-11.6f %-9d %-8.4f"
              % (y, nA, nA / nC, FA / nC, FB / nC, FA - FB, R))
    print()
    print("  说明: A 与 B 必须完全相等(差 0)；R≈1 表示乘性启发式成立。")


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
