# 用户 m04652 的"几何/矩"思路，做成严格判定
#
# 关键观察：在 C 上 minFac(N-p)^5 > N-p，所以 Omega(N-p) <= 4（每个素因子 > N^{1/5}）。
# 于是 1_{Omega=3} 是「多重度型」上的函数，型只有 11 种（1..4 的整数分拆）。
# tau_j(m) = prod_i C(e_i + j - 1, j - 1) 完全由型决定。
# 任何"用 tau_j 的矩做上界"的方案 = 找 a_j 使
#       g(型) := sum_j a_j tau_j(型) >= 1_{sum e = 3}(型)  对所有型
# 则 P3 <= sum_j a_j * M_j,  M_j = E[tau_j]  在 C 上。
# 这是一个 LP，最优值就是「矩方法」的极限。本脚本算出这个极限。

import numpy as np
import math
from math import isqrt
from itertools import combinations_with_replacement
from scipy.optimize import linprog

N = 100000000
z = 40
LO, HI = N // 3 + 1, 2 * N // 3

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i * i::i] = False
    return s

# ---- spf 表，覆盖 [1, HI]，保证完全分解 ----
spf = np.zeros(HI + 1, dtype=np.int32)
isp = sieve(HI)
for p in np.nonzero(isp[:isqrt(HI) + 1])[0]:
    if p < 2: continue
    sl = spf[p::p]
    sl[sl == 0] = p

idx = np.arange(LO, HI + 1)
m_all = N - idx
C = isp[m_all] & ((spf[LO:HI + 1] == 0) | (spf[LO:HI + 1] > z))
nC = int(C.sum())
print("|C| =", nC, "(锚点 495835)")
assert nC == 495835

# ---- 完全分解，得到每个 m 的指数多重集 ----
pos = np.nonzero(C)[0]
cur = (LO + pos).astype(np.int64)
pats = [() for _ in range(cur.size)]      # 占位
exp_lists = [[] for _ in range(cur.size)]
alive = cur > 1
guard = 0
while alive.any() and guard < 40:
    guard += 1
    p = spf[cur].astype(np.int64)
    p[p == 0] = cur[p == 0]               # 剩余为素数
    e = np.zeros(cur.size, dtype=np.int32)
    t = cur.copy()
    for _ in range(40):
        d = alive & (p > 1) & (t % np.maximum(p, 1) == 0)
        if not d.any(): break
        t = np.where(d, t // np.maximum(p, 1), t)
        e += d.astype(np.int32)
    for k in np.nonzero(e > 0)[0]:
        exp_lists[k].append(int(e[k]))
    cur = t
    alive = cur > 1

patterns = [tuple(sorted(x, reverse=True)) for x in exp_lists]
from collections import Counter
cnt = Counter(patterns)
print("\n=== 多重度型分布（C 上，N=1e8）===")
for pat, c in sorted(cnt.items(), key=lambda kv: (sum(kv[0]), kv[0])):
    print("  %-14s Omega=%d  %8d  %.5f" % (str(pat), sum(pat), c, c / nC))

allpats = sorted(cnt.keys(), key=lambda t: (sum(t), t))
M_P = np.array([cnt[p] / nC for p in allpats])

# ---- tau_j(型) ----
def tauj(pat, j):
    v = 1.0
    for e in pat:
        v *= math.comb(e + j - 1, j - 1)
    return float(v)

print("\n=== 矩方法的 LP 极限（只有 j=1..JMAX 可用）===")
print("  JMAX   最优上界    vs 门槛0.30   vs 真值0.1263")
true3 = sum(cnt[p] for p in allpats if sum(p) == 3) / nC
for JMAX in (1, 2, 3, 4, 5, 6, 8):
    A = np.zeros((len(allpats), JMAX))
    for i, pat in enumerate(allpats):
        for j in range(1, JMAX + 1):
            A[i, j - 1] = tauj(pat, j)
    # 约束: g(型) >= 1 若 sum=3, 否则 >= 0   →  -A a <= -b
    b = np.array([1.0 if sum(p) == 3 else 0.0 for p in allpats])
    cj = M_P @ A                      # M_j = E[tau_j]，目标 sum_j a_j M_j
    res = linprog(cj, A_ub=-A, b_ub=-b,
                  bounds=[(-1e5, 1e5)] * JMAX, method="highs")
    if res.status == 0:
        print("  %3d   %10.5f   %+9.4f   %+9.2fx"
              % (JMAX, res.fun, res.fun - 0.30, res.fun / true3))
    else:
        print("  %3d   %s" % (JMAX, res.message))

print("\n真值 P3 = %.6f   门槛 0.30" % true3)
