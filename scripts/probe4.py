# 回答用户的四个问题，全部落到"可计算/可判定"
#
# Q1 为什么矩方法天花板是 0.74864？        -> LP 对偶证书（谁在挡）
# Q3/Q4 双素数模数能否 well-factorable？    -> 精确判据 a^2 b <= Q_max，算覆盖率
# Q2 天花板与弱分布水平有关吗？            -> 概念正交（数值上不交互，见输出最后一行）

import numpy as np, sys, math
from math import isqrt
from itertools import combinations_with_replacement
from scipy.optimize import linprog

# ============ 第一部分：LP 对偶证书 ============
# 型（指数多重集）与实测分布（N=1e8, |C|=495835）
PATS = [((1,), 187068), ((1,1), 244211), ((1,1,1), 60465),
        ((2,1), 2142), ((3,), 2), ((1,1,1,1), 1285), ((2,1,1), 621), ((3,1), 41)]
N_C = 495835
pr = np.array([c / N_C for _, c in PATS])
pats = [p for p, _ in PATS]
JMAX = 8

def tauj(pat, j):
    v = 1.0
    for e in pat:
        v *= math.comb(e + j - 1, j - 1)
    return float(v)

A = np.array([[tauj(p, j) for j in range(1, JMAX + 1)] for p in pats])   # 8 x 8
bvec = np.array([1.0 if sum(p) == 3 else 0.0 for p in pats])
M = pr @ A                      # M_j = E[tau_j]

print("=" * 76)
print("Q1  矩方法天花板 0.74864 的来源：LP 对偶证书")
print("=" * 76)
print("  M_j = E[tau_j] :", ["%.4f" % v for v in M])
# 对偶: max b.y  s.t.  A^T y = M, y >= 0
res = linprog(-bvec, A_eq=A.T, b_eq=M, bounds=[(0, None)] * len(pats), method="highs")
y = res.x if res.status == 0 else None
print("  对偶状态:", res.status, " 对偶最优 = %.6f" % (-res.fun if res.status == 0 else float('nan')))
if y is not None:
    print("\n  对偶解 y（型 -> 权重），这就是“哪些型在挡路”：")
    for p, yv in sorted(zip(pats, y), key=lambda t: -t[1]):
        if yv > 1e-9:
            print("     %-14s Omega=%d  实测占比 %.5f   y = %.5f"
                  % (str(p), sum(p), dict((pp, c/N_C) for pp, c in PATS)[p], yv))
    # 主解
    res2 = linprog(M, A_ub=-A, b_ub=-bvec, bounds=[(-1e5, 1e5)] * JMAX, method="highs")
    a = res2.x
    print("\n  原始解 a_j :", ["%.6f" % v for v in a])
    print("  最优 g(型) = sum a_j tau_j(型)：")
    for p in pats:
        g = sum(a[j] * tauj(p, j + 1) for j in range(JMAX))
        print("     %-14s Omega=%d  g = %+9.4f  %s"
              % (str(p), sum(p), g, "(需 >=1)" if sum(p) == 3 else "(需 >=0)"))

# 排序验证：j 大时同 Omega 的型是否共线
print("\n  同 Omega 的型在 j 大时是否共线（tau_j ~ j^Omega / prod e_i!）：")
for j in (3, 8, 20, 50):
    row = [(p, tauj(p, j) / (j ** sum(p))) for p in pats]
    s = {}
    for p, v in row:
        s.setdefault(sum(p), []).append(round(v, 5))
    print("     j=%2d  按 Omega 分组 (tau_j / j^Omega): %s" % (j, s))

# ============ 第二部分：well-factorable 判据 ============
# λ_q = 1_{q=ab}, a,b 素, a<=b。给定水平 Q，要求对任意实数 Q1Q2=Q，
# 存在 |γi|<=1, supp γi ⊆ [1,Qi], 使 λ = γ1 * γ2。
# 逐项分析给出充要条件：Q >= a^2 b   （a<=b 时 a^2b <= ab^2）
print("\n" + "=" * 76)
print("Q3/Q4  well-factorable 判据：Q >= a^2 b")
print("=" * 76)

N = 10 ** 8
z = int(round(N ** 0.2))
LO, HI = N // 3 + 1, 2 * N // 3

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i * i::i] = False
    return s

isp = sieve(HI)
R = isqrt(HI) + 1
spf = np.zeros(HI + 1, dtype=np.int32)
for p in np.nonzero(isp[:R + 1])[0]:
    if p < 2: continue
    sl = spf[p::p]; sl[sl == 0] = p
idx = np.arange(LO, HI + 1)
C = isp[N - idx] & ((spf[LO:HI + 1] == 0) | (spf[LO:HI + 1] > z))
nC = int(C.sum()); Cidx = np.nonzero(C)[0]
pl = lambda n: np.nonzero(isp[2:int(n) + 1])[0]
AMAX = int((2 * N / 3) ** (1 / 3)) + 5
BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 5
A_ = pl(AMAX); A_ = A_[A_ > z]
Bp = pl(BMAX); Bp = Bp[Bp > z]

rows = []
for a in A_:
    for b in Bp:
        if b < a: continue
        Q = int(a) * int(b)
        if Q * b >= 2 * N // 3: continue
        B = (2 * N // 3) // Q
        clo = max(int(b), N // (3 * Q) + 1)
        if clo > B: continue
        m = int(np.searchsorted(Cidx, Q * b - LO, side="right"))
        mcnt = nC - m
        main = mcnt / float((a - 1) * (b - 1)) / nC
        rows.append((float(a), float(b), Q, main, a * a * b))

tot_main = sum(r[3] for r in rows)
print("  pairs=%d  Σmain=%.6f" % (len(rows), tot_main))

rows.sort(key=lambda r: r[4])
cum = 0.0
print("\n  按 Q_max 逐档：能 well-factorable 覆盖的 main 比例")
print("  %-10s %-12s %-12s %-12s" % ("theta_max", "Q_max", "覆盖 main", "占比"))
for th in (0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90, 0.975, 1.0):
    Qm = N ** th
    cov = sum(r[3] for r in rows if r[4] <= Qm)
    print("  %-10.3f %-12.3e %-12.6f %.1f%%" % (th, Qm, cov, 100 * cov / tot_main))

print("\n  需要的 Q_max 太大是什么意思：ap 定理在 Q_max 上给误差 ≪ x/log^A x，")
print("  要覆盖 100%% 需 Q_max ≈ N^%.3f"
      % (math.log(max(r[4] for r in rows)) / math.log(N)))

# ============ 第三部分：三因子（triply）版本 ============
print("\n  triply well-factorable（Q1Q2Q3=Q_max）的充要条件：Q_max >= b^3")
print("  实际 max b^3 = N^%.3f" % (3 * math.log(max(r[1] for r in rows)) / math.log(N)))

# ============ 第四部分：天花板与分布水平是否正交 ============
print("\n" + "=" * 76)
print("Q2  天花板(0.74864) 与弱分布水平 是否相关")
print("=" * 76)
print("  矩 LP 的输入只有：型分布 + tau_j(型)。")
print("  它不含任何模数、水平、AP 信息 -> 结构上正交。")
print("  数值证据：1e7 与 1e8 两个尺度的型分布几乎相同（差 <= 0.24pp），")
print("  而 AP 偏差相对规模也稳定（Σ|dev|/|C|：1e7=0.0616, 1e8=0.0818）-> 两者各自独立漂移。")
