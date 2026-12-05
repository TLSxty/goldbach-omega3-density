"""校验 A_d 的真实值相对 N3/phi(d) 与 Iz/phi(d) 的位置（1e7 全枚举）。

关键：I_z 的筛必须用全部 p<=z（含整除 N 的 2 和 5）；
     (d,N)=1 只用于 Mobius 求和的模数，不能用于 I_z 的定义。
"""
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
cop = [p for p in allp if N % p != 0]        # 与 N 互素的小素数
m = np.arange(lo, hi + 1, dtype=np.int64)

# --- I_z：必须用全部 p<=z ---
rough = np.ones(LEN, dtype=bool)
for p in allp:
    rough[(N - lo) % p::p] = False
Iz = int(rough.sum())
print(f"|I_z| = {Iz}   (应 545289)")

# --- Omega_z ---
rem = m.copy()
om = np.zeros(LEN, dtype=np.int32)
for p in allp:
    hit = np.nonzero(rem % p == 0)[0]
    while hit.size:
        rem[hit] //= p
        om[hit] += 1
        hit = hit[rem[hit] % p == 0]
big = [int(p) for p in primes_upto(isqrt(hi) + 1) if int(p) > z]
for p in big:
    hit = np.nonzero(rem % p == 0)[0]
    while hit.size:
        rem[hit] //= p
        om[hit] += 1
        hit = hit[rem[hit] % p == 0]
om += (rem > 1)
om[~rough] = 0
N3 = int((om == 3).sum())
print(f"N3 = {N3}   P3 = {N3/Iz:.6f}   (应 60510 / 0.110969)")

n3 = (om == 3)
print(f"\n{'d':>6} {'phi':>6} {'A_d':>8} {'N3/phi':>9} {'Iz/phi':>10} {'A/(N3/phi)':>11}")
items = [(1, 1)]
for p in cop:
    items += [(dd * p, ph * (p - 1)) for dd, ph in items]
items = [it for it in items if it[0] <= z]
items.sort()
for d, ph in items:
    A = int(n3[(m % d) == (N % d)].sum())
    print(f"{d:>6} {ph:>6} {A:>8} {N3/ph:>9.1f} {Iz/ph:>10.1f} {A/(N3/ph):>11.3f}")

# --- 尾部真值 vs N3*S2 vs Iz*S2 ---
allitems = [(1, 1)]
for p in cop:
    allitems += [(dd * p, ph * (p - 1)) for dd, ph in allitems]
allitems = [it for it in allitems if it[0] <= N]
S2 = sum(1.0 / ph for dd, ph in allitems if dd > z)
print(f"\nS2(z) = {S2:.6f}   N3*S2 = {N3*S2:.1f}   Iz*S2 = {Iz*S2:.1f}")
V1 = 1.0
for p in cop:
    V1 *= (1.0 - 1.0 / (p - 1))
print(f"V1 = {V1:.6f}   N3*V1 = {N3*V1:.1f}   |C| ~= {Iz*V1:.1f}")
print(f"0.30|C| = {0.30*Iz*V1:.1f}   budget = {0.30*Iz*V1 - N3*V1:.1f}")
