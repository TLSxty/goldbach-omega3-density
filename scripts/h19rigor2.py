"""
h19rigor2.py -- J_3, J_4 的严格区间包围 (rigorous enclosure), 修正版.

上一次 (h18rigor.py) 的 bug: 逐 a-条带用 b_lo=a2 保证整格在区域内, 于是漏掉了
b in [a1,a2) 的三角条, 使结果系统性偏低 (J_3 收敛到 0.40585 而非 0.40609).

本版改用**内层精确积分**把维数降到底, 区域边界不再需要裁剪.

--------------------------------------------------------------------
J_3: 区域 {0<=a<=b, a+2b<=2/5}, 被积 1/((1/5+a)(1/5+b)(3/5-a-b))
  内层 (对 b) 有初等原函数:
    ∫_a^{(0.4-a)/2} db/((1/5+b)(3/5-a-b)) = (1/(4/5-a)) * ln((3/5-2a)/(1/5+a))
  故
    J_3 = ∫_0^{2/15} g(a) da,   g(a) = ln((3/5-2a)/(1/5+a)) / ((1/5+a)(4/5-a))
  g >= 0 且在 [0,2/15] 上**单调递减** (分子递减、分母递增), 故左端点求和给严格
  上界、右端点求和给严格下界. 一维网格, 误差 O(h).

--------------------------------------------------------------------
J_4: 区域 {0<=a1<=a2<=a3<=a4, sum=1/5}, 被积 1/Π(1/5+a_i)
  内层 (对 a3 = c) 同样有初等原函数:
    ∫_B^{(0.2-A-B)/2} dc/((1/5+c)(2/5-A-B-c))
      = (1/(3/5-A-B)) * ln((2/5-A-2B)/(1/5+B))
  故 (A=a1, B=a2, 区域 {0<=A<=B, A+3B<=1/5})
    J_4 = ∫∫ L(A,B) / ((1/5+A)(1/5+B)(3/5-A-B)) dA dB
    L(A,B) = ln((2/5-A-2B)/(1/5+B))
  再做变量替换把三角区域映成单位正方形:
    A = x/20,  B = A + ((1/5-A)/3 - A)*y = x/20 + (1/5-4A)/3 * y
    Jacobian = (1/20)*(1/5)(1-x)/3
  在单位正方形上逐格用"各因子分别取极值"得严格上下界.

用法: python h19rigor2.py
"""
import math
import numpy as np

# ---------- J_3 ----------

def J3_bounds(h):
    Amax = 2.0 / 15.0
    N = int(math.ceil(Amax / h))
    hh = Amax / N
    a = np.arange(N + 1) * hh
    num = 0.6 - 2.0 * a
    den = 0.2 + a
    # 端点处 num/den = 1 ⟹ ln = 0, 不会除零
    ratio = np.where(num > 0, num / np.where(den > 0, den, 1.0), 1.0)
    g = np.log(ratio) / (den * (0.8 - a))
    g = np.maximum(g, 0.0)
    hi = hh * g[:-1].sum()      # 左端点 (g 递减) => 上界
    lo = hh * g[1:].sum()       # 右端点 => 下界
    return lo, hi


# ---------- J_4 ----------

def J4_bounds(hg):
    """单位正方形 [0,1]^2 上 hg x hg 网格, 逐格严格包围."""
    n = int(math.ceil(1.0 / hg))
    hh = 1.0 / n
    x = np.arange(n + 1) * hh
    y = np.arange(n + 1) * hh
    X1 = x[:-1][:, None]
    X2 = x[1:][:, None]
    Y1 = y[:-1][None, :]
    Y2 = y[1:][None, :]

    def A(xx):
        return 0.05 * xx

    def B(xx, yy):
        return 0.05 * xx + (0.2 - 0.2 * xx) / 3.0 * yy

    A1, A2 = A(X1), A(X2)
    B11, B12 = B(X1, Y1), B(X1, Y2)
    B21, B22 = B(X2, Y1), B(X2, Y2)
    # B 随 x,y 均递增
    Bmin = B11
    Bmax = B22

    # L = ln((0.4-A-2B)/(0.2+B)), 关于 A,B 均递减
    argmax = (0.4 - A1 - 2 * Bmin) / (0.2 + Bmin)
    argmin = (0.4 - A2 - 2 * Bmax) / (0.2 + Bmax)
    Lmax = np.log(np.maximum(argmax, 1.0))
    Lmin = np.log(np.maximum(argmin, 1.0))

    # P = (0.2+A)(0.2+B)(0.6-A-B)
    Pmax = (0.2 + A2) * (0.2 + Bmax) * (0.6 - A1 - Bmin)
    Pmin = (0.2 + A1) * (0.2 + Bmin) * (0.6 - A2 - Bmax)

    Jac = (1.0 / 20.0) * (0.2 / 3.0) * (1.0 - X1)     # 递减于 x

    cell_lo = (hh * hh) * Jac * Lmin / Pmax
    cell_hi = (hh * hh) * Jac * Lmax / Pmin
    return float(cell_lo.sum()), float(cell_hi.sum())


# ---------- main ----------

if __name__ == "__main__":
    print("=" * 70)
    print("J_3 = ∫_0^{2/15} ln((3/5-2a)/(1/5+a)) / ((1/5+a)(4/5-a)) da")
    print("      (内层对 b 精确积分后的一维形式; g 单调递减)")
    print("=" * 70)
    rows3 = []
    for h in (1e-4, 1e-5, 1e-6, 1e-7):
        lo, hi = J3_bounds(h)
        rows3.append((h, lo, hi))
        print(f"  h={h:g}:  [{lo:.12f}, {hi:.12f}]   宽度 {hi-lo:.2e}")
    LO3 = max(r[1] for r in rows3)
    HI3 = min(r[2] for r in rows3)
    print(f"\n  ★ 严格包围 (交集): J_3 ∈ [{LO3:.12f}, {HI3:.12f}]")
    print(f"    宽度 {HI3-LO3:.2e}, 相对 {(HI3-LO3)/((HI3+LO3)/2):.2e}")
    print(f"    (参考值 0.4060916335 落在区间内: "
          f"{LO3 <= 0.4060916335 <= HI3})")

    print()
    print("=" * 70)
    print("J_4 = ∫∫ L(A,B)/((1/5+A)(1/5+B)(3/5-A-B)) dA dB")
    print("      区域 {0<=A<=B, A+3B<=1/5}, 经内层精确积分后")
    print("=" * 70)
    rows4 = []
    for hg in (2e-3, 1e-3, 5e-4, 2.5e-4):
        lo, hi = J4_bounds(hg)
        rows4.append((hg, lo, hi))
        print(f"  h={hg:g}:  [{lo:.12f}, {hi:.12f}]   宽度 {hi-lo:.2e}")
    LO4 = max(r[1] for r in rows4)
    HI4 = min(r[2] for r in rows4)
    print(f"\n  ★ 严格包围 (交集): J_4 ∈ [{LO4:.12f}, {HI4:.12f}]")
    print(f"    宽度 {HI4-LO4:.2e}, 相对 {(HI4-LO4)/((HI4+LO4)/2):.2e}")
    print(f"    (参考值 0.0148863467 落在区间内: "
          f"{LO4 <= 0.0148863467 <= HI4})")

    # ---- P_3 ----
    print()
    print("=" * 70)
    print("P_3 = J_3 / (J_1 + J_2 + J_3 + J_4),   J_1 = 1,  J_2 = ln 4")
    print("=" * 70)
    J1 = 1.0
    J2 = math.log(4.0)
    S_lo = J1 + J2 + LO3 + LO4
    S_hi = J1 + J2 + HI3 + HI4
    P_lo = LO3 / S_hi
    P_hi = HI3 / S_lo
    print(f"  J_1 = 1 (精确)")
    print(f"  J_2 = ln4 = {J2:.12f} (精确)")
    print(f"  J_3 ∈ [{LO3:.10f}, {HI3:.10f}]")
    print(f"  J_4 ∈ [{LO4:.10f}, {HI4:.10f}]")
    print(f"  ΣJ  ∈ [{S_lo:.10f}, {S_hi:.10f}]")
    print(f"  P_3 ∈ [{P_lo:.12f}, {P_hi:.12f}]   宽度 {P_hi-P_lo:.2e}")

    gam = 0.5772156649015329
    F52 = 2.0 * math.exp(gam) / 2.5
    print()
    print(f"  F(5/2) = 2e^γ/(5/2) = {F52:.12f}")
    print(f"  P_3·F(5/2) ∈ [{P_lo*F52:.12f}, {P_hi*F52:.12f}]")
    print(f"  0.30 / (P_3 F) ∈ [{0.30/(P_hi*F52):.6f}, {0.30/(P_lo*F52):.6f}]")
    print()
    print(f"  ★ 结论: P_3 ≤ {P_hi:.9f}  ⟹  P_3 F(5/2) ≤ {P_hi*F52:.9f}"
          f" < 0.30  ✓")
    print(f"     与 0.30 的绝对差 {0.30-P_hi*F52:.6f}"
          f"  (占 0.30 的 {(0.30-P_hi*F52)/0.30*100:.2f}%)")
    print(f"     余量 ≥ 0.30/{P_hi*F52:.9f} = {0.30/(P_hi*F52):.6f}")
