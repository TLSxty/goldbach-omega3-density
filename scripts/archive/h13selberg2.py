"""
h13selberg2.py — Selberg 在 D = N^{1/4}（误差只需 level D^2 = N^{1/2}，FT Lemma 4.10 恰好覆盖）
的界 1/(V1*G(D)) 随 N 的走向。

判据：  T_N/|C_N| <= <c>*P3 / (G(D)*V1)
取 D = N^{1/4}，误差涉及 [d1,d2] <= D^2 = N^{1/2}。
"""
import numpy as np, math, sys
from math import isqrt

GAMMA = 0.5772156649015329
P3 = 0.144657013684
CBAR = 1.318712
P3PP = CBAR * P3


def primes_upto(n):
    if n < 2: return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for p in range(2, isqrt(n) + 1):
        if s[p]: s[p*p::p] = False
    return np.nonzero(s)[0].astype(np.int64)


def gen_h(pr, N, Dmax):
    """[(d, prod_{p|d} 1/(p-2))]，平方自由、z-光滑、(d,N)=1、d<=Dmax"""
    out = []
    n = len(pr)
    def rec(i, d, h):
        if i == n:
            out.append((d, h)); return
        rec(i + 1, d, h)
        p = pr[i]
        if N % p != 0 and d * p <= Dmax:
            rec(i + 1, d * p, h / (p - 2))
    rec(0, 1, 1.0)
    out.sort()
    return out


def analyse(e):
    N = 10 ** e
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N: z += 1
    while z ** 5 > N: z -= 1
    pr = primes_upto(z)
    V1 = 1.0
    for p in pr:
        if N % p: V1 *= 1.0 - 1.0 / (p - 1)

    D14 = int(round(N ** 0.25))          # Selberg 参数
    D12 = int(round(N ** 0.5))           # 需要的分布水平 = D^2

    hh = gen_h(pr, N, D14)
    G = sum(h for _, h in hh)
    ratio = 1.0 / (V1 * G)
    bound = P3PP * ratio
    print(f"e={e:>2}  z={z:>5}  V1={V1:.6f}  D14={D14:>8}  #d={len(hh):>7}  "
          f"G={G:7.4f}  1/(V1G)={ratio:.5f}  bound={bound:.6f}  margin={0.30/bound:.4f}")
    return ratio, bound


if __name__ == "__main__":
    print(f"P3'' = <c>*P3 = {P3PP:.6f}   目标 0.30")
    for e in ([int(a) for a in sys.argv[1:]] or [7, 8, 9, 10, 11]):
        analyse(e)
