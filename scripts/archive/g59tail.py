"""精确测量 Mobius 截断的尾巴：T_N = sum_{d|P(z)} mu(d) A_d。

恒等式：对每个 m，sum_{d | gcd(N-m,P(z))} mu(d) = [N-m 是 z-粗糙的]。
把 d 截断到 D = floor(sqrt(N))，尾巴就是
    Tail = sum_{m: g_m>1} sum_{d | g_m, d > D} mu(d)
其中 g_m = (N-m) 的 z-光滑部分（只取素因子 <= z）。

本脚本对 m3 = {m in I_z : Omega_z(m)=3} 逐个完全分解 N-m，直接算出：
  * T（g_m=1 的个数，即真值）
  * sum_{d<=D} mu(d) A_d  （无符号和有符号两种）
  * Tail 的精确值
  * 预算 0.30|C| - N3*V1
"""
import sys
import numpy as np
from math import isqrt, log, exp

MU = 0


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


def sqfree_divisors(rad):
    """rad 是平方自由的整数，返回所有约数与 mu。"""
    ps = []
    r = rad
    p = 2
    while p * p <= r:
        if r % p == 0:
            ps.append(p)
            r //= p
        p += 1
    if r > 1:
        ps.append(r)
    out = [(1, 1)]
    for p in ps:
        out += [(d * p, -m) for (d, m) in out]
    return out


def study(N, blk=2000000):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo = N // 3 + 1
    hi = 2 * N // 3
    primes = primes_upto(isqrt(hi))
    small = [int(p) for p in primes_upto(z)]

    # 1) m3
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
    m3 = np.concatenate(m3) if m3 else np.array([], dtype=np.int64)
    N3 = m3.size
    V1 = 1.0
    for p in small:
        if N % p:
            V1 *= 1 - 1 / (p - 1)
    D = isqrt(N)
    print('N=%d z=%d |I_z|=%d N3=%d V1=%.6f N3*V1=%.1f D=%d'
          % (N, z, Iz, N3, V1, N3 * V1, D))

    # 2) 逐个分解 N-m
    spf = np.arange(isqrt(hi) + 1)
    for p in range(2, isqrt(len(spf) - 1) + 1):
        if spf[p] == p:
            spf[p * p::p] = np.minimum(spf[p * p::p], p)

    T = 0
    tail_signed = 0
    tail_abs = 0
    trunc_abs = 0.0
    trunc_signed = 0.0
    nmulti = 0
    hist = {}
    for mm in m3:
        n = int(N - mm)
        g = 1
        r = n
        for p in small:
            if r % p == 0:
                g *= p
                while r % p == 0:
                    r //= p
        if g == 1:
            T += 1
            continue
        nmulti += 1
        divs = sqfree_divisors(g)
        ts = 0
        ta = 0
        for (d, mu) in divs:
            if d <= D:
                trunc_signed += mu
                trunc_abs += 1
            else:
                ts += mu
                ta += 1
        tail_signed += ts
        tail_abs += ta
        hist[len(divs)] = hist.get(len(divs), 0) + 1

    budget = 0.30 * (Iz * V1) - N3 * V1
    print('  T (真值)                = %d' % T)
    print('  N3*V1                   = %.1f' % (N3 * V1))
    print('  T - N3*V1               = %.1f' % (T - N3 * V1))
    print('  非粗糙 m 的个数          = %d' % nmulti)
    print('  Tail(signed)            = %d   = %.5f * N3' % (tail_signed, tail_signed / N3))
    print('  Tail(abs count)         = %d   = %.5f * N3' % (tail_abs, tail_abs / N3))
    print('  trunc(|E| count)        = %d   = %.5f * N3' % (trunc_abs, trunc_abs / N3))
    print('  budget 0.30|C|-N3V1     = %.1f  = %.5f * N3' % (budget, budget / N3))
    print('  |Tail|/budget           = %.4f' % (abs(tail_signed) / budget))
    print('  div-count histogram     = %s'
          % sorted(hist.items())[:8])
    return T


if __name__ == '__main__':
    for e in [int(x) for x in sys.argv[1:]] or [7]:
        study(10 ** e)
        print('-' * 70)
