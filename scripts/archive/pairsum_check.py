# -*- coding: utf-8 -*-
"""pairsum_check: 核对"pair 求和"与"直接 Omega=3 计数"是否一致。

这是整个数值链条的地基：如果 sum_Q cnt_Q != P3，说明 pair 枚举
把 Omega>=4 的 m 也计进去了（或重复计数），那么
"S(L) = 主项 + 二维筛尾" 的预算就是在给一个更大（更松）的量做界，
结论需要重新表述。

用法: python pairsum_check.py [N]
"""
import sys, math
import numpy as np

N = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 7
z = int(round(N ** 0.2))
LO, HI = N // 3 + 1, 2 * N // 3
print("N=%d z=%d" % (N, z))


def sieve(n):
    a = np.ones(n + 1, dtype=bool)
    a[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if a[i]:
            a[i * i::i] = False
    return a


sv = sieve(HI)
allp = [int(p) for p in np.nonzero(sieve(HI))[0]]
sm = [p for p in allp if p <= z]

# C = { p : p 素数, N/3 < p < 2N/3, P^-(N-p) > z }
C = sv.copy()
C[:LO] = False
C[HI:] = False
for q in sm:
    C[N % q::q] = False
nC = int(C.sum())
P = [int(p) for p in np.nonzero(C)[0]]
Ms = [N - p for p in P]
print("|C| = %d" % nC)

# 最小素因子表（到 2N/3）
mf = np.zeros(HI + 1, dtype=np.int64)
for p in sm:
    sl = mf[p::p]
    sl[sl == 0] = p


def omega_full(m):
    """m 的完全分解（m 的所有素因子都 > z，且 m < 2N/3 < z^5，故最多 4 个因子）"""
    fs = []
    r = m
    while r > 1:
        q = int(mf[r]) if r <= HI else 0
        if q == 0:
            # 剩下的是 > z 的素因子，但 r 可能超出表；用试除兜底
            q = None
            for pp in allp:
                if pp * pp > r:
                    break
                if r % pp == 0:
                    q = pp
                    break
            if q is None:
                fs.append(r)
                break
        fs.append(q)
        r //= q
    return fs


Omega = np.zeros(len(Ms), dtype=np.int64)
for i, m in enumerate(Ms):
    fs = omega_full(m)
    Omega[i] = len(fs)

dist = {}
for k in range(1, 6):
    dist[k] = int((Omega == k).sum())
print("Omega 分布（个数 / 占比）：")
for k in range(1, 6):
    if dist[k]:
        print("   Omega=%d  %8d  %.6f" % (k, dist[k], dist[k] / nC))
P3_exact = dist[3] / nC

# ---- pair 求和（与 band9 相同的枚举口径）----
AMAX = int((2 * N / 3) ** (1 / 3)) + 5
BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 5
A = [p for p in allp if p > z and p <= AMAX]
Bp = [p for p in allp if p > z and p <= BMAX]
Cidx = np.nonzero(C)[0]

sum_cnt_strict = 0          # 只计 Omega=3 的
sum_cnt_all = 0             # 计所有 Omega>=3 的
sum_main = 0.0
pairs = 0
for a in A:
    for b in Bp:
        if b < a:
            continue
        Q = a * b
        if Q * b >= 2 * N // 3:
            continue
        B = (2 * N // 3) // Q
        clo = max(b, N // (3 * Q) + 1)
        if clo > B:
            continue
        pairs += 1
        # p ≡ N (mod Q), c=(N-p)/Q ∈ [clo, B]  <=>  N - Q*B <= p <= N - Q*clo
        plo = N - Q * B
        phi = N - Q * clo
        i0 = int(np.searchsorted(Cidx, plo, side="left"))
        i1 = int(np.searchsorted(Cidx, phi, side="right"))
        for idx in range(i0, i1):
            m = int(Ms[idx])
            c = m // Q
            if m % Q != 0:
                continue
            if not (clo <= c <= B):
                continue
            sum_cnt_all += 1
            if Omega[idx] == 3:
                sum_cnt_strict += 1
        mcount = int(np.searchsorted(Cidx, N - Q * b, side="left"))
        sum_main += mcount / ((a - 1) * (b - 1)) / nC

print("pairs = %d" % pairs)
print("P3 直接计数                 = %.6f" % P3_exact)
print("pair 求和（只 Omega=3）      = %.6f" % (sum_cnt_strict / nC))
print("pair 求和（所有 Omega>=3）   = %.6f" % (sum_cnt_all / nC))
print("主项 sum main               = %.6f" % sum_main)
