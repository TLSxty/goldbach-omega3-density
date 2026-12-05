"""判别式里的所需常数 C：S(D) + C*S2(D) + eps <= 0.30*V1/P3。"""
import numpy as np
from math import isqrt

SIZES = {7: dict(z=25, Iz=545289, N3=60510, C=158418),
         8: dict(z=39, Iz=4957370, N3=618183, C=1305242)}
EPS = {7: 0.0026, 8: 0.00125}   # sum_{d<=z}|E_d| / N3


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def run(e):
    N = 10 ** e
    z, Iz, N3, Cs = SIZES[e]['z'], SIZES[e]['Iz'], SIZES[e]['N3'], SIZES[e]['C']
    ps = [int(p) for p in primes_upto(z) if N % int(p) != 0]
    items = [(1, 1, 0)]
    for p in ps:
        items += [(dd * p, ph * (p - 1), w + 1) for dd, ph, w in items]
    items = [it for it in items if it[0] <= N]
    V1 = 1.0
    for p in ps:
        V1 *= (1.0 - 1.0 / (p - 1))
    P3 = N3 / Iz
    rhs = 0.30 * V1 / P3
    tot = sum(1.0 / ph for _, ph, _ in items)
    print(f"=== N=10^{e} z={z} V1={V1:.6f} P3={P3:.6f} rhs=0.30V1/P3={rhs:.5f} ===")
    print(f"{'D':>9} {'theta':>7} {'S(D)':>9} {'S2(D)':>9} {'所需C':>9}")
    for D in [z, 2 * z, int(N**0.25), int(N**0.2857), int(N**0.30),
              int(N**0.3435), int(N**0.35), z * z, int(N**0.40),
              int(N**0.45), isqrt(N), int(N**0.60)]:
        s1 = sum(((-1)**w) / ph for dd, ph, w in items if dd <= D)
        s2 = tot - sum(1.0 / ph for dd, ph, w in items if dd <= D)
        need = (rhs - s1 - EPS[e]) / s2 if s2 > 1e-12 else float('inf')
        print(f"{D:>9} {np.log(D)/np.log(N):>7.4f} {s1:>9.6f} {s2:>9.6f} {need:>9.3f}")
    print()


for ee in (7, 8):
    run(ee)
