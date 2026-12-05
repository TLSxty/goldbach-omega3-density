"""验证「固定最小素因子 q1 + 筛到 y=z^t」的链条是否真的成立。

链条：  T = sum_{q1} #{q2,q3 : q1q2q3 in I_z, N-q1q2q3 是 z-粗糙的}
          <= sum_{q1} M_{q1} * V(y) * F(s_{q1})
        M_{q1} = #{q2,q3 : q1q2q3 in I_z}（Omega_z=3 且最小素因子为 q1 的 m 的个数）
        V(y)   = prod_{p<=y, p|N 不成立} (1 - 1/(p-1))
        s_{q1} = nu * (1-u1) / (t/5) = 5*nu*(1-u1)/t
"""
import sys
import numpy as np
from math import isqrt, log, exp

MR = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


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
        idx = idx[(rem[idx] % p) == 0]
        if idx.size == 0:
            continue
        if p <= z:
            rough[idx] = False
        while idx.size:
            rem[idx] //= p
            om[idx] += 1
            keep = (rem[idx] % p) == 0
            idx = idx[keep]
    om += (rem > 1)
    return om, rough


def Ftable(upto=8.0, h=1e-5):
    n = int(upto / h) + 2
    F = np.empty(n)
    lag = int(round(1.0 / h))
    for i in range(n):
        u = i * h
        if u < 1e-12:
            F[i] = 0.0
        elif u <= 3.0:
            F[i] = 2 * exp(0.5772156649015329) / u
        else:
            j = i - 1
            if j - lag >= 0 and j - 1 - lag >= 0:
                F[i] = (F[j] * (j * h) + 0.5 * h * (F[j - lag] + F[j - 1 - lag])) / u
            else:
                F[i] = 2 * exp(0.5772156649015329) / u
    return F, h


def Fat(F, h, u):
    i = int(u / h)
    if i < 0:
        return 0.0
    if i >= len(F) - 1:
        return F[-1]
    f = (u - i * h) / h
    return F[i] * (1 - f) + F[i + 1] * f


def V1(y, N, primes):
    v = 1.0
    for p in primes:
        p = int(p)
        if p > y:
            break
        if N % p:
            v *= 1 - 1.0 / (p - 1)
    return v


def study(N, t, nu, blk=2000000):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    primes = primes_upto(isqrt(hi))
    small = [int(p) for p in primes_upto(z)]
    y = z ** t

    # m3
    m3 = []
    Iz = 0
    a = lo
    while a <= hi:
        b = min(a + blk - 1, hi)
        om, rough = omegaz_seg(a, b, z, primes)
        Iz += int(rough.sum())
        sel = np.nonzero(rough & (om == 3))[0] + a
        if sel.size:
            m3.append(sel)
        a = b + 1
    m3 = np.concatenate(m3)
    N3 = m3.size

    spf_small = small

    from collections import defaultdict
    Mq = defaultdict(int)
    T = 0
    for mm in m3:
        x = int(mm)
        # m 是 z-粗糙的，最小素因子 > z；用试除到 cbrt 找最小素因子
        q1 = x
        lim = int(round(x ** (1.0 / 3))) + 2
        for p in primes:
            p = int(p)
            if p > lim:
                break
            if x % p == 0:
                q1 = p
                break
        Mq[q1] += 1
        # 判 N-m 是否 z 粗糙
        n = int(N - mm)
        r = n
        ok = True
        for p in spf_small:
            if r % p == 0:
                ok = False
                break
        if ok:
            T += 1

    Vz = V1(z, N, small)
    Vy = V1(y, N, small)
    F, h = Ftable()
    bound = 0.0
    for q1, M in sorted(Mq.items()):
        u1 = log(q1) / log(N)
        s = 5 * nu * (1 - u1) / t
        bound += M * Vy * Fat(F, h, s)
    C = Iz * Vz
    print('N=%.0e z=%d y=%.2f t=%.2f nu=%.2f | V1(z)=%.6f V1(y)=%.6f Vy/Vz=%.4f(=1/t?)'
          % (N, z, y, t, nu, Vz, Vy, Vy / Vz))
    print('  |I_z|=%d N3=%d |C|~%.1f T=%d  T/|C|=%.6f'
          % (Iz, N3, C, T, T / C))
    print('  bound = %.1f  = %.5f * N3   bound/|C| = %.6f   余量 = %.4f   bound/T = %.3f'
          % (bound, bound / N3, bound / C, 0.30 / (bound / C), bound / T))
    print('  #q1 groups = %d   top: %s'
          % (len(Mq), sorted(((M, q) for q, M in Mq.items()), reverse=True)[:5]))
    sys.stdout.flush()


if __name__ == '__main__':
    N = 10 ** int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 7
    for t in (0.6, 0.7, 0.8, 1.0):
        for nu in (0.5,):
            study(N, t, nu)
            print('-' * 70)
