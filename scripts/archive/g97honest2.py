"""诚实的尾部上界（修正 g96 的 /d 错误，用 phi(d)）。

对 d | P(z)、(d,N)=1、平方自由：
  A_d = #{m in I_z : m == N (mod d)}
      = #{m in [lo,hi] : m == N (mod d), P^-(m) > z}
      <= (LEN/d) * prod_{p<=z, p∤d}(1-1/p) * F(s_d) * (1+o(1))
      = |I_z| * F(s_d) / phi(d) * (1+o(1)),        s_d = log(LEN/d)/log(z)
  且 A_d <= LEN/d + 1（AP 里的元素个数）。
  （F 是 Brun/Selberg 上界筛函数，F >= 1 恒成立；"平凡计数" |I_z|/phi(d)
    介于下界 f(s_d)|I_z|/phi(d) 与上界 F(s_d)|I_z|/phi(d) 之间，
    但只有上界是可证的。）

判据：  T/N3 <= S(D) + sum_{d<=D}|E_d|/N3 + tail(D)/N3 <= 0.30*V1/P3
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
    F[:m3] = g / np.maximum(u[:m3], h * 0.5)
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
    if s <= 1e-3:
        return 1e6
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
          f"P3={P3:.6f}  V1={V1:.6f}  预算={budget:.5f}")
    print(f"  平方自由 z-光滑 d 总数 = {len(ds)}")
    print(f"{'D':>8} {'th':>5} {'S(D)':>7} {'sum|E|/N3':>10} {'tail/N3':>9} "
          f"{'总':>7} {'余量':>6} {'判定':>5}")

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
                if dd > LEN:
                    tail += 1.0
                    continue
                sd = log(LEN / dd) / log(z)
                bd = Iz * Fval(max(sd, 1e-3)) / ph
                cap = LEN / dd + 1.0
                tail += min(bd, cap)
        tot = S + Etot / N3 + tail / N3
        print(f"{D:>8} {log(D)/log(N):>5.3f} {S:>7.4f} {Etot/N3:>10.4f} "
              f"{tail/N3:>9.4f} {tot:>7.4f} {budget/tot:>6.3f} "
              f"{'PASS' if tot <= budget else 'FAIL':>5}")


if __name__ == "__main__":
    run(10 ** 7, 25, [25, 630, 2531, 5012])
    run(10 ** 8, 39, [39, 1585, 6310, 10000])
