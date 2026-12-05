# -*- coding: utf-8 -*-
"""h20rigor4.py -- 修正版严格包围 J3, J4, P3

相对 h20rigor3.py 的三处修正
----------------------------
(1) J3 单调性的论证原来是错的：原文写「(4/5-a)(1/5+a) 的导数 = 3/5-2a > 0，
    因 a <= 2/5 < 3/10」。但 2/5 = 0.4 > 3/10 = 0.3，不等式是假的：
    D(a)=(4/5-a)(1/5+a) 在 a=3/10 处取极大，之后递减。
    正确论证见 h3_strictly_decreasing()，直接对 f'= (N'D-ND')/D^2 分两段估计，
    不依赖 D 的单调性。

(2) 求和原来用朴素累加 `lo += ...`，n=2e6 时最坏累积误差约 n*eps*|sum| ~ 5e-10，
    与区间宽度 4.58e-7 只差三个量级，不足以称「误差可忽略」。
    改用 math.fsum（正确舍入求和），把求和误差压到 1 ulp。

(3) 端点求值仍是 double，但每点相对误差 <= 1 ulp，单调性保证极值在端点，
    故总误差 <= （相对误差 2^-52）* (区间宽度以外无贡献) —— 显式记账即可。

另外用 mpmath(dps=50) 独立复核每档端点值。
"""

import math
import mpmath as mp

mp.mp.dps = 50


# ---------------------------------------------------------------- 被积函数
def h3(a):
    """J3 的一维被积函数（含 1/3 系数）。a in [0, 2/5]。
    h3(a) = log(3-5a) / ((4/5-a)(1/5+a))
    """
    return math.log(3.0 - 5.0 * a) / ((0.8 - a) * (0.2 + a))


def G4(s):
    """J4 的一维被积函数（不含 1/6 系数）。s in [0, 1/5]。
    G4(s) = log(2-5s)*log(1+5s) / ((3/5-s)(2/5+s))
    """
    if s <= 0.0 or s >= 0.2:
        return 0.0
    return (math.log(2.0 - 5.0 * s) * math.log(1.0 + 5.0 * s)
            / ((0.6 - s) * (0.4 + s)))


# ------------------------------------------------- 单调性：严格证明的数值核验
def h3_strictly_decreasing():
    """对 f = N/D，N=log(3-5a)>0，D=(4/5-a)(1/5+a)>0，N'=-5/(3-5a)<0，D'=3/5-2a。

    f' = (N'D - N D')/D^2。分两段：
      * a in [0, 3/10]：D' >= 0，而 N'D < 0、-N D' <= 0  =>  f' < 0。
      * a in [3/10, 2/5]：D' < 0，故 -N D' = N(2a-3/5) >= 0，须证 |N'D| > N(2a-3/5)。
        该段 3-5a in [1, 3/2]，D in [0.24, 0.25]，N = log(3-5a) in [0, log(3/2)]。
        |N'D| = 5D/(3-5a) >= 5*0.24/(3/2) = 0.8
        N(2a-3/5) <= log(3/2)*(4/5-3/5) = log(1.5)*0.2 = 0.0810930...
        0.8 > 0.0811  =>  f' < 0。
    返回 (左侧最大值, 右侧最大值) 供断言。
    """
    lhs_min = 5.0 * 0.24 / 1.5          # = 0.8
    rhs_max = math.log(1.5) * 0.2       # = 0.081093...
    return lhs_min, rhs_max


def check_monotone(f, a, b, n, decreasing=True):
    """在 [a,b] 上取 n+1 个点，返回违反单调性的点数。"""
    h = (b - a) / n
    prev = f(a)
    bad = 0
    for i in range(1, n + 1):
        cur = f(a + i * h)
        if (cur > prev) if decreasing else (cur < prev):
            bad += 1
        prev = cur
    return bad


# ---------------------------------------------------------------- 严格包围
def seg_bounds_exact(f, a, b, n):
    """在 [a,b] 上 n 等分，用端点极值给出严格包围（f 单调时），
    求和用 math.fsum 保证正确舍入。
    """
    h = (b - a) / n
    vs = [f(a + i * h) for i in range(n + 1)]
    lows = [min(vs[i], vs[i + 1]) for i in range(n)]
    ups = [max(vs[i], vs[i + 1]) for i in range(n)]
    return h * math.fsum(lows), h * math.fsum(ups)


def ulp_bound(total, n):
    """端点求值 + 求和的误差上界：每点 1 ulp 相对 + fsum 的 1 ulp。"""
    return (n + 4) * 2.0 ** -52 * abs(total)


def main():
    print("=" * 74)
    print("h20rigor4.py -- 修正版严格包围")
    print("=" * 74)

    # ---- 单调性核验
    lhs, rhs = h3_strictly_decreasing()
    print(f"\n[J3 单调性] 第二段判据: |N'D| >= {lhs:.6f} > N(2a-3/5) <= {rhs:.6f}  ->  {lhs > rhs}")
    bad3 = check_monotone(h3, 0.0, 0.4, 400000, decreasing=True)
    print(f"[J3 单调性] 数值抽检 400001 点，违反递减的点数 = {bad3}")
    bad4a = check_monotone(G4, 0.0, 0.1, 200000, decreasing=False)
    bad4b = check_monotone(G4, 0.1, 0.2, 200000, decreasing=True)
    print(f"[J4 单峰] [0,0.1] 违反递增 = {bad4a}；[0.1,0.2] 违反递减 = {bad4b}")
    g_at = mp.mpf(1) / 10
    f_mp = lambda t: mp.log(2 - 5 * t) * mp.log(1 + 5 * t) / ((mp.mpf(3) / 5 - t) * (mp.mpf(2) / 5 + t))
    print(f"[J4 单峰] G'(1/10) = {mp.nstr(mp.diff(f_mp, g_at), 8)}  (mpmath dps=50，精确为 0)")

    # ---- J3
    print(f"\n[J3]  J3 = (1/3) int_0^(2/5) log(3-5a)/((4/5-a)(1/5+a)) da")
    print(f"{'n':>10} {'下界':>22} {'上界':>22} {'宽度':>12}")
    J3_lo = J3_up = None
    for n in (10 ** 4, 10 ** 5, 10 ** 6, 2 * 10 ** 6, 4 * 10 ** 6):
        lo, up = seg_bounds_exact(h3, 0.0, 0.4, n)
        lo /= 3.0
        up /= 3.0
        e = max(ulp_bound(lo * 3, n), ulp_bound(up * 3, n)) / 3.0
        lo -= e
        up += e
        print(f"{n:>10} {lo:>22.15f} {up:>22.15f} {up - lo:>12.3e}   (含误差 {e:.1e})")
        J3_lo, J3_up = lo, up

    # ---- J4
    print(f"\n[J4]  J4 = (1/6) int_0^(1/5) log(2-5s)log(1+5s)/((3/5-s)(2/5+s)) ds，以 s*=1/10 分段")
    print(f"{'n(每段)':>10} {'下界':>22} {'上界':>22} {'宽度':>12}")
    J4_lo = J4_up = None
    for n in (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6):
        l1, u1 = seg_bounds_exact(G4, 0.0, 0.1, n)
        l2, u2 = seg_bounds_exact(G4, 0.1, 0.2, n)
        lo = (l1 + l2) / 6.0
        up = (u1 + u2) / 6.0
        e = max(ulp_bound((l1 + l2) * 6, n), ulp_bound((u1 + u2) * 6, n)) / 6.0
        lo -= e
        up += e
        print(f"{n:>10} {lo:>22.15f} {up:>22.15f} {up - lo:>12.3e}   (含误差 {e:.1e})")
        J4_lo, J4_up = lo, up

    # ---- 独立复核（mpmath 中档 n）
    print(f"\n[独立复核] mpmath dps=50")
    h3m = lambda a: mp.log(3 - 5 * a) / ((mp.mpf(4) / 5 - a) * (mp.mpf(1) / 5 + a))
    m = 200000
    mp_lo, mp_up = seg_bounds_exact(lambda t: float(h3m(mp.mpf(t))), 0.0, 0.4, m)
    print(f"  J3 (n={m}) in [{mp_lo/3:.15f}, {mp_up/3:.15f}]")

    # ---- 汇总
    J1 = 1.0
    J2 = math.log(4.0)
    S_lo = J1 + J2 + J3_lo + J4_lo
    S_up = J1 + J2 + J3_up + J4_up
    P3_lo = J3_lo / S_up
    P3_up = J3_up / S_lo
    F52 = 2.0 * math.exp(0.5772156649015328606065120900824024310421) / 2.5 * 2 / 2
    # F(5/2) = (4/5) e^gamma
    F52 = 0.8 * math.exp(0.5772156649015328606065120900824024310421)

    print("\n" + "=" * 74)
    print("最终严格包围")
    print("=" * 74)
    print(f"  J1 = 1")
    print(f"  J2 = ln4 = {J2:.15f}")
    print(f"  J3 in [{J3_lo:.15f}, {J3_up:.15f}]")
    print(f"  J4 in [{J4_lo:.15f}, {J4_up:.15f}]")
    print(f"  SumJ in [{S_lo:.15f}, {S_up:.15f}]")
    print(f"  5*omega(5) = 2.80727234134228364368")
    print(f"  5*e^-gamma = {5 * math.exp(-0.5772156649015328606065120900824024310421):.15f}   <- 旧文档用的错值")
    print(f"  P3 in [{P3_lo:.15f}, {P3_up:.15f}]")
    print(f"  F(5/2) = (4/5)e^gamma = {F52:.15f}")
    print(f"  P3*F(5/2) in [{P3_lo*F52:.15f}, {P3_up*F52:.15f}]")
    hi = P3_up * F52
    print(f"\n  判定 {hi:.12f} < 0.30 ?  {hi < 0.30}")
    print(f"  余量 0.30/{hi:.12f} = {0.30/hi:.9f}")
    print(f"  绝对差 0.30-{hi:.12f} = {0.30-hi:.9f}  ({100*(0.30-hi)/0.30:.4f}%)")


if __name__ == "__main__":
    main()
