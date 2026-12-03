"""定量诊断：E_d 的小，是来自逐 Q 的小，还是来自跨 Q 的抵消？

对固定 d，把 A_d 拆成 sum_Q A_{Q,d}（Q=q1q2 固定，q3 落在该 AP 里），
主项 E_{Q,d} = A_{Q,d} - (#q3 区间里的期望)。比较

   以太网式三角不等式 sum_Q |A_{Q,d} - E_{Q,d}|     （可证的写法）
   实际值           |sum_Q (A_{Q,d} - E_{Q,d})| = |E_d|   （真实的抵消）

比值就是这个方向上的"三角不等式损失"。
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

rough_m = np.ones(LEN, dtype=bool)
for p in allp:
    rough_m[m % p == 0] = False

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
om[~rough_m] = 0
m3 = rough_m & (om == 3)
N3 = int(m3.sum())

# 有序三元组列表 (q1<=q2<=q3)
Qmax = int(X / z) + 2
ps = primes_upto(Qmax + 2)
ps = ps[ps > z]
tri = []
for q1 in ps:
    if q1 ** 3 > 2 * X:
        break
    for q2 in ps:
        if q2 < q1:
            continue
        Q = q1 * q2
        if Q * q1 > 2 * X:
            break
        q3s = ps[(ps >= q2) & (ps * Q >= lo) & (ps * Q <= hi)]
        for q3 in q3s:
            tri.append((int(Q), int(q3)))
print(f"三元组数 = {len(tri)}   (N3 = {N3})")

Ds = [3, 7, 33, 253]
dlist = []
for D in Ds:
    dlist.append(D)

print(f"\n{'d':>4} {'A_d':>7} {'N3/phi':>9} {'|E_d|':>7} "
      f"{'sum_Q|E_Qd|':>12} {'loss':>8} {'#Q':>5}")
for d in dlist:
    ph = 1
    dd = d
    for p in allp:
        if dd % p == 0:
            ph *= p - 1
            while dd % p == 0:
                dd //= p
    A = int(m3[(m % d) == (N % d)].sum())
    # 逐 Q 分组
    byQ = {}
    for Q, q3 in tri:
        byQ.setdefault(Q, []).append(q3)
    s_abs = 0.0
    s_net = 0.0
    for Q, lst in byQ.items():
        # 该 Q 下，模 d 的剩余类要求 q3*Q == N (mod d)
        # 若 gcd(Q,d)>1，则可能无解或多解；这里按"每个 q3 一个指示"直接数
        cnt = {}
        for q3 in lst:
            r = (q3 * Q) % d
            cnt[r] = cnt.get(r, 0) + 1
        # 期望：把该 Q 的 q3 平均分到 gcd(Q,d) 个可及剩余类
        from math import gcd
        g = gcd(Q, d)
        tot = len(lst)
        exp = tot / (ph / g) if ph > g else 0.0
        for r, c in cnt.items():
            s_abs += abs(c - exp)
            s_net += (c - exp)
    E = A - N3 / ph
    loss = s_abs / max(abs(s_net), 1e-9)
    print(f"{d:>4} {A:>7} {N3/ph:>9.1f} {abs(E):>7.1f} "
          f"{s_abs:>12.1f} {loss:>8.1f} {len(byQ):>5}")
