"""核对 (H) 在 theta = 1/2 处的实际误差量级。

修正后：线性筛参数 u = log D / log z = 5*theta（不是 logX/logD）。
N=1e7, z=25, D=N^0.5=3162, u=2.5, F(2.5)=2e^g/2.5=1.424858。

检验：
  A_d = #{m in I_z : Omega(m)=3, m = N mod d},  d 为 z-光滑、平方自由、与 N 互素
  E_d = A_d - N3/phi(d)
  预算 = 0.30*|C| - N3*V1*F(u)
"""
import numpy as np
from math import gcd, isqrt, log, exp

G = 0.5772156649015329
N = 10 ** 7
z = 25
lo = N // 3 + 1
hi = 2 * N // 3
LEN = hi - lo + 1
X = 2 * N / 3


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0].astype(np.int64)


PR = primes_upto(hi)

# ---- Omega(m) for m in [0,hi] ----
om = np.zeros(hi + 1, np.int8)
tmp = np.arange(hi + 1, dtype=np.int64)
for p in primes_upto(isqrt(hi)):
    p = int(p)
    idx = np.arange(p, hi + 1, p, dtype=np.int64)
    while idx.size:
        keep = (tmp[idx] % p) == 0
        if not keep.any():
            break
        idx = idx[keep]
        tmp[idx] //= p
        om[idx] += 1
om[tmp > 1] += 1
del tmp

omv = om[lo:hi + 1]
del om

# ---- rough wrt z ----
rough = np.ones(LEN, bool)
for p in primes_upto(z):
    p = int(p)
    rough[(-lo) % p::p] = False

ind3 = rough & (omv == 3)
N3 = int(ind3.sum())
Izm = int(rough.sum())
print('N=1e7 z=%d  |I_z|=%d  N3=%d  N3/|I_z|=%.6f'
      % (z, Izm, N3, N3 / Izm))

# ---- |C| and Num: N-m rough ----
nrough = np.ones(LEN, bool)
for p in primes_upto(z):
    p = int(p)
    nrough[(N - lo) % p::p] = False
Cm = rough & nrough
Cb = int(Cm.sum())
Num = int((ind3 & nrough).sum())
print('|C|=%d  Num=%d  Num/|C|=%.6f' % (Cb, Num, Num / Cb))

# ---- V1 ----
V1 = 1.0
for p in primes_upto(z):
    p = int(p)
    if N % p:
        V1 *= 1 - 1 / (p - 1)
print('V1=%.6f   |I_z|*V1=%.1f  (|C|=%d)' % (V1, Izm * V1, Cb))

# ---- phi ----
Dmax = int(N ** 0.5)
phi = np.arange(Dmax + 1)
for p in range(2, Dmax + 1):
    if phi[p] == p:  # prime
        phi[p::p] -= phi[p::p] // p

# ---- z-smooth squarefree d <= Dmax, (d,N)=1 ----
small = [int(p) for p in primes_upto(z)]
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
print('#d up to D=%d : %d' % (Dmax, len(ds)))

ms = np.nonzero(ind3)[0] + lo
tot = 0.0
mx = 0.0
rows = []
for d in ds:
    A = int((ms % d == N % d).sum())
    E = A - N3 / phi[d]
    tot += abs(E)
    mx = max(mx, abs(E))
    rows.append((d, A, E))
print('sum|E_d| = %.1f   max|E_d| = %.1f  (N3=%d)' % (tot, mx, N3))
print('relative  sum|E_d|/N3 = %.5f' % (tot / N3))

F25 = 2 * exp(G) / 2.5
budget = 0.30 * Cb - N3 * V1 * F25
print()
print('F(2.5)=%.6f  N3*V1*F = %.1f  (Num=%d)  ratio %.4f'
      % (F25, N3 * V1 * F25, Num, N3 * V1 * F25 / Num))
print('0.30|C| = %.1f ; budget for sum|E_d| = %.1f' % (0.30 * Cb, budget))
print('sum|E_d| = %.1f  ->  uses %.2f%% of budget' % (tot, 100 * tot / budget))

print()
print('largest |E_d| :')
for d, A, E in sorted(rows, key=lambda r: -abs(r[2]))[:12]:
    print('  d=%4d  A=%6d  N3/phi=%9.1f  E=%+9.1f' % (d, A, N3 / phi[d], E))

# theta=0.4 comparison
for th in (0.4, 0.45):
    Dt = int(N ** th)
    s = sum(abs(E) for d, A, E in rows if d <= Dt)
    print('theta=%.2f D=%d : sum|E| = %.1f' % (th, Dt, s))
