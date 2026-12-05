"""诊断：Omega_z 分布。"""
import numpy as np
from math import isqrt

N = 10 ** 7
lo, hi = N // 3 + 1, 2 * N // 3
LEN = hi - lo + 1


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


z = 25
allp = [int(p) for p in primes_upto(z)]
m = np.arange(lo, hi + 1, dtype=np.int64)
rough = np.ones(LEN, dtype=bool)
for p in allp:
    rough[(N - lo) % p::p] = False
Iz = int(rough.sum())

rem = m.copy()
om = np.zeros(LEN, dtype=np.int32)
for p in allp:
    hit = np.nonzero(rem % p == 0)[0]
    while hit.size:
        rem[hit] //= p
        om[hit] += 1
        hit = hit[rem[hit] % p == 0]
print("after small primes: max om(on rough) =", int(om[rough].max()))

big = [int(p) for p in primes_upto(isqrt(hi) + 1) if int(p) > z]
print("len(big) =", len(big), " max =", big[-1])
for p in big:
    hit = np.nonzero(rem % p == 0)[0]
    while hit.size:
        rem[hit] //= p
        om[hit] += 1
        hit = hit[rem[hit] % p == 0]
om += (rem > 1)
print("after big primes: max om(on rough) =", int(om[rough].max()))
print("rough: #rem>1 =", int((rem[rough] > 1).sum()))
om[~rough] = 0
h = np.bincount(om)
print("full histogram:")
for k in range(len(h)):
    if h[k]:
        print(f"  om={k}: {h[k]}  ({h[k]/Iz:.6f})")
print("sum over rough =", int(om[rough].sum()), " Iz =", Iz)
