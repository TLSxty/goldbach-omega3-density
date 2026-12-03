"""把「无条件能走多远」精确量化。

Möbius 分解：  T = sum_{d|P(z), (d,N)=1} mu(d) A_d = N3*V1 + sum_d mu(d) E_d
                E_d = A_d - N3/phi(d)

d <= z 段：引理 B'（Polya-Vinogradov）给 sum|E_d| = o(N3)。
z < d <= sqrt(N) 段：没有任何已知定理。本脚本对比三种界：

  (a) 真实值      sum |E_d|                        （不可证，但给下界参考）
  (b) 平凡界      sum N3*(1 - 1/phi(d))            （每个 E_d < N3）
  (c) 区间长度界  sum (2N/(3d) + 1)                （A_d 的取值个数）
  (d) 大筛界      sqrt(#d) * sqrt(sum|E_d|^2) 的解析版本，见文中

判据：需要 sum|E_d| <= 0.30|C| - N3*V1 = (0.785 - 0.2905) N3 = 0.4945 N3  (at 1e7)
"""
import sys
import numpy as np
from math import isqrt, log

EULER = 0.5772156649015329


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0].astype(np.int64)


def study(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    L = log(N)
    pr = primes_upto(isqrt(hi))

    # m3 = {m in I_z : Omega_z(m)=3}
    LEN = hi - lo + 1
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    om = np.zeros(LEN, np.int8)
    rough = np.ones(LEN, bool)
    for p in pr:
        p = int(p)
        if p * p > hi:
            break
        idx = np.arange((-lo) % p, LEN, p, dtype=np.int64)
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
            idx = idx[(rem[idx] % p) == 0]
    om += (rem > 1)
    Iz = int(rough.sum())
    m3 = np.nonzero(rough & (om == 3))[0] + lo
    N3 = int(m3.size)
    del rem, om, rough

    small = [int(p) for p in pr if p <= z]
    T = 0
    for mm in m3:
        n = int(N - mm)
        ok = True
        for p in small:
            if n % p == 0:
                ok = False
                break
        if ok:
            T += 1
    V1 = 1.0
    for p in small:
        if N % p:
            V1 *= 1 - 1.0 / (p - 1)
    C = Iz * V1

    D = isqrt(N)
    sq = np.ones(D + 1, bool)
    for p in pr:
        p = int(p)
        if p * p > D:
            break
        sq[p * p::p * p] = False
    phi = np.arange(D + 1, dtype=np.float64)
    phi[0] = 1
    for p in small:
        if p > D:
            break
        phi[p::p] *= (1 - 1.0 / p)

    real = triv = span = 0.0
    nsm = nbig = 0
    for d in range(1, D + 1):
        if not sq[d]:
            continue
        dd = d
        for p in small:
            if p > d:
                break
            if dd % p == 0:
                dd //= p
        if dd != 1 or int(np.gcd(d, N)) != 1:
            continue
        A_d = int(np.count_nonzero((m3 % d) == (N % d)))
        E = A_d - N3 / phi[d]
        if d <= z:
            real += abs(E)
            nsm += 1
        else:
            real += abs(E)
            triv += N3 * (1 - 1.0 / phi[d])
            span += 2 * N / (3 * d) + 1
            nbig += 1

    budget = 0.30 * C - N3 * V1
    print('N=%.0e z=%d |I_z|=%d N3=%d V1=%.6f |C|=%.1f T=%d T/|C|=%.6f'
          % (N, z, Iz, N3, V1, C, T, T / C))
    print('  #d<=z : %d    #z<d<=sqrtN : %d' % (nsm, nbig))
    print('  N3*V1 = %.1f (%.4f N3)   0.30|C| = %.1f (%.3f N3)   budget = %.1f (%.4f N3)'
          % (N3 * V1, V1, 0.30 * C, 0.30 * C / N3, budget, budget / N3))
    print('  (a) 真实 sum|E_d|        = %10.1f = %.5f N3   %s  (占预算 %.1f%%)'
          % (real, real / N3, 'PASS' if real <= budget else 'FAIL',
             100 * real / budget))
    print('  (b) 平凡界 sum N3(1-1/phi) = %10.1f = %.3f N3   FAIL  (超预算 %.0f 倍)'
          % (triv, triv / N3, triv / budget))
    print('  (c) 区间界 sum(2N/(3d)+1)  = %10.1f = %.3f N3   FAIL  (超预算 %.0f 倍)'
          % (span, span / N3, span / budget))
    print('  ==> 真实值与可证界之间差 %.0f 倍' % (triv / real))
    sys.stdout.flush()


if __name__ == '__main__':
    for e in (int(a) for a in sys.argv[1:] or ['7']):
        study(10 ** e)
