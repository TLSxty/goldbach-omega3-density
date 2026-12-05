# s0.py —— 主项 Sum_Q 1/phi(Q) 的精确值与解析极限
#
# S0(N) = sum_{z < a <= b, a,b 素数, a*b^2 < 2N/3} 1/((a-1)(b-1))
#
# 用前缀和 + searchsorted 计算（O(#a * log)），可跑到 N=1e18。
# 同时数值算解析极限  I = int_{1/5}^{1/3} log((1-t)/(2t)) dt/t

import numpy as np
import sys
from math import isqrt, log


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return np.nonzero(s)[0]


def S0(N, verbose=True):
    z = int(round(N ** 0.2))
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2

    pp = primes_upto(BMAX)                      # 全部候选素数
    w = 1.0 / (pp.astype(float) - 1.0)          # 1/(p-1)
    pref = np.concatenate(([0.0], np.cumsum(w)))  # pref[i] = sum_{j<i} w[j]

    aa = pp[(pp > z) & (pp <= Y)]
    tot = 0.0
    n = 0
    for a in aa:
        a = int(a)
        B = int((2.0 * N / (3.0 * a)) ** 0.5)
        if B < a:
            continue
        hi = int(np.searchsorted(pp, B, side='right'))   # <= B 的个数
        lo = int(np.searchsorted(pp, a, side='left'))     # < a 的个数
        if hi <= lo:
            continue
        inner = float(pref[hi] - pref[lo])
        tot += inner / (a - 1.0)
        n += hi - lo
    if verbose:
        print("  N=%-6.0e z=%-6d Y=%-7d pairs=%d  S0=%.6f"
              % (N, z, Y, n, tot))
    return tot


def integral_limit(lo_t=0.2, hi_t=1.0 / 3.0, m=2000000):
    t = np.linspace(lo_t, hi_t, m)
    f = np.zeros_like(t)
    ok = t > 0
    f[ok] = np.log((1.0 - t[ok]) / (2.0 * t[ok])) / t[ok]
    return float(np.trapz(f, t))


def main():
    print("=== 解析极限 I = int_{1/5}^{1/3} log((1-t)/(2t)) dt/t ===")
    for m in (20001, 200001, 2000001):
        print("   n=%-8d I = %.8f" % (m, integral_limit(0.2, 1.0 / 3.0, m)))
    print()
    print("=== S0(N) 实测 ===")
    exps = [int(x) for x in (sys.argv[1:] or [8, 9, 10, 12, 15, 18])]
    for e in exps:
        S0(10.0 ** e if e >= 15 else 10 ** e)


if __name__ == "__main__":
    main()
