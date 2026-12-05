"""诚实的尾部上界 v3 —— 只在基本引理成立的区间用 F，其余用平凡计数。

对 d | P(z)、平方自由、(d,N)=1：
  令 Y = LEN/d（AP 里的元素个数）。
  * 若 Y >= z   (即 s_d = logY/logz >= 1)：
        A_d <= |I_z| * F(s_d) / phi(d) * (1+o(1))
        —— Brun/Selberg 上界筛（基本引理），无条件。
  * 若 Y < z：筛不出任何东西，只能用 A_d <= Y + 1。
"""
import numpy as np
from math import isqrt, log

_FTAB = None

def _build_F(h=2e-5):
    global _FTAB
    if _FTAB is not None:
        return _FTAB
    u = np.arange(0.0, 14.0 + 2 * h, h)
    F = np.zeros_like(u)
    g = 2.0 * 0.5772156649015329
    m3 = int(np.searchsorted(u, 3.0))
    F[:m3] = g / np.maximum(u[:m3], 1.0)      # u<1 不用，占位
    lag = int(round(1.0 / h))
    for i in range(m3 + 1, len(u)):
        G = F[i - 1] * u[i - 1]
        if i - 1 - lag >= 0 and i - 2 - lag >= 0:
            G += 0.5 * h * (F[i - 1 - lag] + F[i - 2 - lag])
        F[i] = G / u[i]
    _FTAB = (u, F)
    return _FTAB

def Fval(s):
    u, F = _build_F()
    if s <= 1.0:
        return float(F[int(np.searchsorted(u, 1.0))])
    if s >= u[-1]:
        return float(F[-1])
    return float(np.interp(s, u, F))


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def run(N, z, Ds):
    lo, hi = N // 3 + 1, 2 * N // 3
    LEN = hi - lo + 1
    allp = [int(p) for p in primes_upto(z)]
    m = np.arange(lo, hi + 1, dtype=np.int64)

    rough = np.ones(LEN, dtype=bool)
    for p in allp:
        rough[m % p == 0] = False
    Iz = int(rough.sum())

    rem = m.copy()
    om = np.zeros(LEN, dtype=np.int32)
    for p in allp:
        hit = np.nonzero(rem % p == 0)[0]
        while hit.size:
            rem[hit] //= p
            om[hit] += 1
            hit = hit[rem[hit] % p == 0]
    for p in [int(q) for q in primes_upto(isqrt(hi) + 1) if int(q) > z]:
        hit = np.nonzero(rem % p == 0)[0]
        while hit.size:
            rem[hit] //= p
            om[hit] += 1
            hit = hit[rem[hit] % p == 0]
    om += (rem > 1)
    om[~rough] = 0
    m3 = rough & (om == 3)
    N3 = int(m3.sum())

    V1 = 1.0
    for p in allp:
        if N % p:
            V1 *= 1.0 - 1.0 / (p - 1)

    ds = [(1, 1, 0)]
    for p in allp:
        if N % p:
            ds += [(dd * p, ph * (p - 1), k + 1) for dd, ph, k in ds]
    ds.sort()

    P3 = N3 / Iz
    budget = 0.30 * V1 / P3
    print(f"\n===== N=1e{int(round(log(N, 10)))}  z={z}  |I_z|={Iz}  N3={N3}  "
          f"P3={P3:.6f}  预算={budget:.5f}")
    print(f"  LEN/z = {LEN//z}  (超过此值的 d 只能用平凡计数)")
    print(f"{'D':>8} {'th':>5} {'S(D)':>7} {'|E|/N3':>8} {'tail/N3':>9} "
          f"{'总(不计E)':>10} {'余量':>6} {'判定':>5}")

    for D in Ds:
        S = 0.0
        Etot = 0.0
        tail = 0.0
        for dd, ph, k in ds:
            if dd <= D:
                S += ((-1) ** k) / ph
                A = int(m3[(m % dd) == (N % dd)].sum())
                Etot += abs(A - N3 / ph)
            else:
                Y = LEN / dd
                if Y < z:
                    tail += Y + 1.0
                else:
                    tail += Iz * Fval(log(Y) / log(z)) / ph
        base = S + tail / N3
        print(f"{D:>8} {log(D)/log(N):>5.3f} {S:>7.4f} {Etot/N3:>8.4f} "
              f"{tail/N3:>9.4f} {base:>10.4f} {budget/base:>6.3f} "
              f"{'PASS' if base <= budget else 'FAIL':>5}"
              f"   [含实测E: {base+Etot/N3:.4f}]")


if __name__ == "__main__":
    run(10 ** 7, 25, [3, 7, 11, 25, 630])
    run(10 ** 8, 39, [3, 7, 11, 39, 1585])
