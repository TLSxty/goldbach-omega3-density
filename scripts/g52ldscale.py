"""在 theta=1/2 处测 (H) 的误差总和随 N 的增长。

对 N = 1e7, 1e8, 1e9，把 z-光滑模数 d <= sqrt(N) 按大小分档，
统计 sum|A_d - N3/phi(d)| 与 N3 的比值，判定 (H) 在渐近上是否还成立。
"""
import sys
import numpy as np
from math import isqrt, log, exp


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0].astype(np.int64)


def omegaz_seg(lo, hi, z, primes):
    """返回 om(m) 与 rough(m)（P^-(m) > z），m in [lo,hi]。"""
    L = hi - lo + 1
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    om = np.zeros(L, np.int8)
    rough = np.ones(L, bool)
    for p in primes:
        p = int(p)
        if p * p > hi:
            break
        idx = np.arange((-lo) % p, L, p, dtype=np.int64)
        if idx.size == 0:
            continue
        hit = (rem[idx] % p) == 0
        if not hit.any():
            continue
        idx = idx[hit]
        if p <= z:
            rough[idx] = False
        while idx.size:
            rem[idx] //= p
            om[idx] += 1
            keep = (rem[idx] % p) == 0
            idx = idx[keep]
    om += (rem > 1)
    return om, rough


def study(N, nblk=None, blk=2000000):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo = N // 3 + 1
    hi = 2 * N // 3
    L = log(N)
    primes = primes_upto(isqrt(hi))
    small = [int(p) for p in primes_upto(z)]

    m3 = []
    Iz = 0
    step = blk
    a = lo
    while a <= hi:
        b = min(a + step - 1, hi)
        om, rough = omegaz_seg(a, b, z, primes)
        Iz += int(rough.sum())
        sel = np.nonzero(rough & (om == 3))[0] + a
        if sel.size:
            m3.append(sel)
        a = b + 1
    m3 = np.concatenate(m3) if m3 else np.array([], dtype=np.int64)
    N3 = m3.size
    print('N=%d z=%d |I_z|=%d N3=%d N3/|I_z|=%.6f'
          % (N, z, Iz, N3, N3 / Iz))

    V1 = 1.0
    for p in small:
        if N % p:
            V1 *= 1 - 1 / (p - 1)
    print('V1=%.6f  |I_z|*V1=%.1f  N3*V1=%.1f' % (V1, Iz * V1, N3 * V1))

    Dmax = isqrt(N)
    phi = np.arange(Dmax + 1)
    for p in range(2, Dmax + 1):
        if phi[p] == p:
            phi[p::p] -= phi[p::p] // p

    ds = []

    def rec(i, cur):
        if cur > 1:
            ds.append(cur)
        for j in range(i, len(small)):
            p = small[j]
            if cur * p > Dmax:
                break
            if N % p == 0:
                continue
            rec(j + 1, cur * p)

    rec(0, 1)
    ds.sort()
    print('#d(z-smooth, sqfree, |N-1) up to sqrt(N)=%d : %d'
          % (Dmax, len(ds)))

    buckets = [(1, z), (z + 1, int(z ** 1.5)), (int(z ** 1.5) + 1, z * z),
               (z * z + 1, Dmax)]
    names = ['d<=z       ', 'z<d<=z^1.5 ', 'z^1.5<d<=z^2', 'z^2<d<=N^.5 ']
    cnt = [0] * 4
    sabs = [0.0] * 4
    smain = [0.0] * 4
    tot = 0.0
    totmain = 0.0
    for d in ds:
        A = int((m3 % d == (N % d)).sum())
        E = A - N3 / phi[d]
        tot += abs(E)
        totmain += N3 / phi[d]
        for i, (a_, b_) in enumerate(buckets):
            if a_ <= d <= b_:
                cnt[i] += 1
                sabs[i] += abs(E)
                smain[i] += N3 / phi[d]
                break
    print('%-14s %8s %12s %10s' % ('bucket', '#d', 'sum|E_d|', '/N3'))
    for i in range(4):
        print('%-14s %8d %12.1f %10.5f'
              % (names[i], cnt[i], sabs[i], sabs[i] / N3))
    print('%-14s %8d %12.1f %10.5f'
          % ('TOTAL', len(ds), tot, tot / N3))
    print('trivial main sum  sum_d N3/phi(d) = %.1f = %.3f * N3'
          % (totmain, totmain / N3))
    print('budget check: 0.30|C| - N3 V1 F(5/2), |C|~|I_z|V1')
    for th, s in ((0.2, 1.0), (0.3333, 3.0), (0.4, 2.5), (0.5, 2.0)):
        F = (2 * exp(0.5772156649015329) / s) if s <= 3 else None
        pass
    print()
    return dict(N=N, z=z, Iz=Iz, N3=N3, V1=V1, nd=len(ds), tot=tot,
                cnt=cnt, sabs=sabs, totmain=totmain)


if __name__ == '__main__':
    for e in [int(x) for x in sys.argv[1:]] or [7, 8]:
        study(10 ** e)
        print('-' * 70)
