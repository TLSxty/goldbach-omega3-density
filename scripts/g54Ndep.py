"""目标量对 N 的依赖。

关键恒等式（对合 m <-> N-m）：
  目标量 T = #{m in [N/3,2N/3] : m 粗糙, N-m 粗糙, Omega(N-m)=3}
代换 n = N-m（区间 [N/3,2N/3] 在该对合下不变）：
  T = #{n : N-n 粗糙, n 粗糙, Omega(n)=3}
    = #{n in I_z : Omega_z(n)=3, N-n 粗糙}       (n 粗糙 => Omega = Omega_z)
    = R(z)
所以 T 就是"Omega_z(m)=3 且 N-m 无 <=z 素因子"的计数。
"""
import sys
import numpy as np
from math import isqrt


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0].astype(np.int64)


def singfac(N):
    s = 2.0
    n = N
    p = 2
    while p * p <= n and p < 10 ** 6:
        if n % p == 0:
            while n % p == 0:
                n //= p
            if p > 2:
                s *= (p - 1) / (p - 2)
        p += 1 if p == 2 else 2
    if n > 1 and n > 2:
        s *= (n - 1) / (n - 2)
    return s


def run(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo = N // 3 + 1
    hi = 2 * N // 3
    L = hi - lo + 1
    small = [int(p) for p in primes_upto(z)]

    # m 侧：Omega(m) 全分解 + 粗糙掩码
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    om = np.zeros(L, np.int8)
    rough = np.ones(L, bool)
    for p in primes_upto(isqrt(hi) + 1):
        p = int(p)
        base = (-lo) % p
        idx = np.arange(base, L, p, dtype=np.int64)
        if idx.size == 0:
            continue
        if p <= z:
            rough[idx] = False
        hit = idx[(rem[idx] % p) == 0]
        while hit.size:
            rem[hit] //= p
            om[hit] += 1
            hit = hit[(rem[hit] % p) == 0]
    om += (rem > 1).astype(np.int8)

    Iz = int(rough.sum())
    N3 = int((rough & (om == 3)).sum())

    # N-m 侧：粗糙掩码
    nrough = np.ones(L, bool)
    for p in small:
        nrough[(N - lo) % p::p] = False

    Cb = int((rough & nrough).sum())
    T = int((rough & nrough & (om == 3)).sum())   # = R(z)
    T2 = int((rough & (om == 3)).sum())            # 不要求 N-m 粗糙

    ratio = T / Cb if Cb else 0.0
    S = singfac(N)
    print('N=%-9d z=%-3d |I_z|=%-8d N3=%-6d N3/Iz=%.6f  |C|=%-7d T=%-6d '
          'T/|C|=%.6f  S(N)=%.3f  R/P3=%.3f'
          % (N, z, Iz, N3, N3 / Iz, Cb, T, ratio, S, ratio / 0.14465519))
    return ratio, S, N3 / Iz, T2 / Iz


if __name__ == '__main__':
    P3 = 0.14465519
    print('P3 = %.8f   0.30/P3 = %.4f' % (P3, 0.30 / P3))
    print('恒等式: T = #{m in I_z : Omega_z(m)=3, N-m 粗糙}')
    print()
    ns = [10 ** 7, 9999998, 8388608, 9999990,
          2 * 3 * 5 * 7 * 11 * 13 * 17 * 19, 10000002, 2 * 3 * 1666667]
    for N in ns:
        try:
            run(N)
        except Exception as e:
            print('N=%d failed: %s' % (N, e))
        sys.stdout.flush()
