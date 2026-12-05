"""把 q3 的 AP 与 (q1,q2) 的求和交换：定量检验这条路是否可行。

链条：
  T = sum_{d|P(z)} mu(d) A_d = N3*S(D) + sum_{d<=D} mu(d) E_d + sum_{d>D} mu(d) A_d
  A_d = sum_{Q=q1q2} #{q3 in ((N/3)/Q, X/Q] : q3 素, q1q2q3 == N mod d}

对每个 (Q,d) 需要 A_d^{(Q)} 的可证上界：
  (a) BV 型（d <= sqrt(L_Q)）：误差可忽略
  (b) 若 L_Q < d：该 AP 里至多 1 个元素  -> 上界 1
  (c) 否则用 Brun-Titchmarsh：2*L_Q/(phi(d)*log(L_Q/d))

比较这三种口径下的 sum_d b_d 与预算。
"""
import numpy as np
from math import isqrt, log

N = 10 ** 7
z = 25
lo, hi = N // 3 + 1, 2 * N // 3
LEN = hi - lo + 1
X = 2.0 * N / 3.0


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


allp = [int(p) for p in primes_upto(z)]
m = np.arange(lo, hi + 1, dtype=np.int64)

# m 自身的粗糙性（注意：是 m % p，不是 (N-lo)%p）
rough_m = np.ones(LEN, dtype=bool)
for p in allp:
    rough_m[m % p == 0] = False
Iz = int(rough_m.sum())

# Omega(m)（m 粗糙时即 Omega_z）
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
om[~rough_m] = 0
m3 = rough_m & (om == 3)
N3 = int(m3.sum())
print(f"|I_z|={Iz}  N3={N3}  P3={N3/Iz:.6f}")

# ---- (q1,q2) 对与 Q 分布 ----
Qmax = int(X / z) + 2
pr = primes_upto(Qmax + 2)
ps = pr[pr > z]
cntQ = np.zeros(Qmax + 2, dtype=np.int64)
for q1 in ps:
    if q1 * q1 > Qmax:
        break
    hi_q2 = Qmax // q1
    q2s = ps[(ps >= q1) & (ps <= hi_q2)]
    if q2s.size:
        np.add.at(cntQ, q1 * q2s, 1)
npairs = int(cntQ.sum())
print(f"#(q1,q2) 对 = {npairs}   Qmax={Qmax}")

Qz = np.nonzero(cntQ)[0]
LQ = N / (3.0 * Qz)          # 每个 Q 对应的 q3 区间长度
cQ = cntQ[Qz].astype(float)

# ---- d 列表 ----
Ds = [253, 630]              # theta ~ 0.3435 / 0.40
dlist = [(1, 1)]
for p in [int(q) for q in primes_upto(z)]:
    if N % p == 0:
        continue
    dlist += [(dd * p, ph * (p - 1)) for dd, ph in dlist]
dlist = sorted([(dd, ph) for dd, ph in dlist if dd <= max(Ds)])

print(f"\n{'d':>5} {'phi':>5} {'A_d':>8} {'N3/phi':>9} {'E_d':>9} "
      f"{'b_BT':>9} {'b_triv':>9}")
tot_E = tot_BT = tot_triv = 0.0
for d, ph in dlist:
    A = int(m3[(m % d) == (N % d)].sum())
    E = A - N3 / ph
    # (b)+(c) 口径
    bBT = 0.0
    for L, c in zip(LQ, cQ):
        if L < d:
            bBT += c
        else:
            bBT += c * min(L / d + 1.0, 2.0 * L / (ph * log(L / d)))
    # 纯平凡口径
    btriv = float(np.sum(cQ * np.minimum(LQ / d + 1.0, N3)))
    tot_E += abs(E)
    tot_BT += bBT
    tot_triv += btriv
    print(f"{d:>5} {ph:>5} {A:>8} {N3/ph:>9.1f} {E:>9.1f} "
          f"{bBT:>9.0f} {btriv:>9.0f}")

print(f"\n精确 sum|E_d|      = {tot_E:.1f}")
print(f"BT/平凡口径 sum b_d = {tot_BT:.1f}")
print(f"纯平凡   sum b_d    = {tot_triv:.1f}")
