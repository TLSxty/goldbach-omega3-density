"""决定性检验：尾部用平凡计数 A_d <= |I_z|/phi(d) 是否已经够？

判据（PROOF_budget.md v3）：
    T/N3 <= S(D) + sum_{d<=D}|E_d|/N3 + C_triv*S2(D),   C_triv = |I_z|/N3 = 1/P3
    目标 T/N3 <= 0.30*V1/P3

若 S(D) + C_triv*S2(D) 单独就已经 <= 预算，则尾部完全不需要任何 AP 定理，
缺口只剩 d<=D 的 sum|E_d|。
"""
import numpy as np
from math import isqrt, log

def primes_upto(n):
    if n < 2: return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i*i::i] = False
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

    rem = m.copy(); om = np.zeros(LEN, dtype=np.int32)
    for p in allp:
        hit = np.nonzero(rem % p == 0)[0]
        while hit.size:
            rem[hit] //= p; om[hit] += 1
            hit = hit[rem[hit] % p == 0]
    for p in [int(q) for q in primes_upto(isqrt(hi) + 1) if int(q) > z]:
        hit = np.nonzero(rem % p == 0)[0]
        while hit.size:
            rem[hit] //= p; om[hit] += 1
            hit = hit[rem[hit] % p == 0]
    om += (rem > 1)
    om[~rough] = 0
    m3 = rough & (om == 3)
    N3 = int(m3.sum())

    # V1 = prod(1-1/(p-1)), p<=z, p∤N
    V1 = 1.0
    for p in allp:
        if N % p: V1 *= 1.0 - 1.0 / (p - 1)

    # 全部平方自由 z-光滑 d 的 (d, phi(d))
    ds = [(1, 1)]
    for p in allp:
        if N % p: ds += [(dd * p, ph * (p - 1)) for dd, ph in ds]
    ds.sort()

    P3 = N3 / Iz
    budget = 0.30 * V1 / P3
    Ctriv = Iz / N3
    print(f"\n===== N=10^{int(round(log(N,10)))}  z={z}  |I_z|={Iz}  N3={N3}")
    print(f"      P3={P3:.6f}  V1={V1:.6f}  预算 0.30*V1/P3 = {budget:.5f}  "
          f"C_triv = |I_z|/N3 = {Ctriv:.3f}")
    print(f"{'D':>10} {'theta':>6} {'S(D)':>8} {'S2(D)':>8} "
          f"{'Ctriv*S2':>9} {'小计':>8} {'sum|E|/N3':>10} {'总':>8} {'判定':>5}")
    for D in Ds:
        S = sum(mu / ph for dd, ph in ds if dd <= D for mu in (1,))
        # 带 mu 的 S(D)
        S = 0.0
        for dd, ph in ds:
            if dd <= D:
                # mu(dd): 平方自由，用素因子个数判号；这个列表全平方自由
                k = 0; t = dd; q = 2
                for p in allp:
                    if t % p == 0: k += 1; t //= p
                S += ((-1) ** k) / ph
        S2 = sum(1.0 / ph for dd, ph in ds if dd > D)
        sub = S + Ctriv * S2
        Etot = 0.0
        for dd, ph in ds:
            if dd <= D:
                A = int(m3[(m % dd) == (N % dd)].sum())
                Etot += abs(A - N3 / ph)
        tot = sub + Etot / N3
        th = log(D) / log(N)
        print(f"{D:>10} {th:>6.3f} {S:>8.4f} {S2:>8.4f} {Ctriv*S2:>9.4f} "
              f"{sub:>8.4f} {Etot/N3:>10.4f} {tot:>8.4f} "
              f"{'PASS' if tot <= budget else 'FAIL':>5}")

if __name__ == "__main__":
    run(10**7, 25, [25, 630, 2531, 5012])
    run(10**8, 39, [39, 1585, 6310, 10000])
