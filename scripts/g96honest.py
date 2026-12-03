"""诚实的尾部上界：不用任何 AP 定理，只用"区间长度 / d"×基本引理。

对 d | P(z)、(d,N)=1：
    A_d = #{m in I_z : m == N (mod d)}
        <= #{m in [lo,hi] : m == N (mod d), P^-(m) > z}
        <= (LEN/d) * V(z) * F(s_d) * (1+o(1)),    s_d = log(LEN/d)/log(z)
（Brun/Selberg 上界筛，无条件；F 是线性筛上界函数）
且 |I_z| = LEN * V(z) * (1+o(1))，故

    A_d <= |I_z| * F(s_d) / d * (1+o(1))

于是尾部完全不需要 AP 定理，只需要数 Σ_{d>D} F(s_d)/d。
本脚本把这个量与预算直接对比。
"""
import numpy as np
from math import isqrt, log

# ---- F(u) 表（上界筛函数，u = log(level)/log(z)）----
_FTAB = None

def _build_F(h=2e-5):
    global _FTAB
    if _FTAB is not None:
        return _FTAB
    u = np.arange(0.0, 12.0 + 2 * h, h)
    F = np.zeros_like(u)
    g = 2.0 * 0.5772156649015329
    m3 = np.searchsorted(u, 3.0)
    F[:m3] = g / np.maximum(u[:m3], h)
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
    if s <= 0:
        return 1.0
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
    Vm = 1.0
    for p in allp:
        Vm *= 1.0 - 1.0 / p

    ds = [(1, 1)]
    for p in allp:
        if N % p:
            ds += [(dd * p, ph * (p - 1)) for dd, ph in ds]
    ds.sort()

    P3 = N3 / Iz
    budget = 0.30 * V1 / P3
    print(f"\n===== N=1e{int(round(log(N, 10)))}  z={z}  |I_z|={Iz}  N3={N3}")
    print(f"  P3={P3:.6f}  V1={V1:.6f}  Vm={Vm:.6f}  LEN*Vm={LEN*Vm:.0f}"
          f"  (|I_z|/(LEN*Vm)={Iz/(LEN*Vm):.6f})")
    print(f"  预算 0.30*V1/P3 = {budget:.5f}")
    print(f"{'D':>8} {'theta':>6} {'S(D)':>8} {'sum|E|/N3':>10} "
          f"{'tail_ub/N3':>11} {'总':>8} {'余量':>7} {'判定':>5}")

    for D in Ds:
        S = 0.0
        Etot = 0.0
        for dd, ph in ds:
            if dd > D:
                continue
            k = 0
            t = dd
            for p in allp:
                if t % p == 0:
                    k += 1
                    t //= p
            S += ((-1) ** k) / ph
            A = int(m3[(m % dd) == (N % dd)].sum())
            Etot += abs(A - N3 / ph)

        tail = 0.0
        for dd, ph in ds:
            if dd <= D:
                continue
            if dd > LEN:
                # 该 AP 里至多 1 个元素
                tail += 1.0
                continue
            sd = log(LEN / dd) / log(z)
            bd = (LEN / dd) * Vm * Fval(max(sd, 1.0))
            tail += min(bd, LEN / dd + 1.0)
        tail /= N3

        tot = S + Etot / N3 + tail
        print(f"{D:>8} {log(D)/log(N):>6.3f} {S:>8.4f} {Etot/N3:>10.4f} "
              f"{tail:>11.4f} {tot:>8.4f} {budget/tot:>7.3f} "
              f"{'PASS' if tot <= budget else 'FAIL':>5}")


if __name__ == "__main__":
    run(10 ** 7, 25, [25, 160, 630, 1600, 2531])
    run(10 ** 8, 39, [39, 400, 1585, 4000, 6310])
