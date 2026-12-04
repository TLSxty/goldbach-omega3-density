#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
h20rigor3.py -- 严格区间包围 J3, J4, SumJ, P3, P3*F(5/2)

对应补篇 C（PROOF_C_numeric.md）的 C.2-C.4。

核心方法
--------
两个多重积分都先用部分分式把内层积掉，降成一维：

    J3 = (1/3) * int_0^{2/5} log((3/5-a)/(1/5)) / ((4/5-a)(1/5+a)) da        (C.1)

    J4 = (1/6) * int_0^{1/5} phi1(s) * phi2(s) ds                            (C.3)
         phi1(s) = log((2/5-s)/(1/5))                     严格递减, phi1(0)=log2, phi1(1/5)=0
         phi2(s) = log((1/5+s)/(1/5)) / ((3/5-s)(2/5+s))   严格递增

降成一维后，被积函数是分段单调的：
  * J3 的被积函数在 [0, 2/5] 上严格递减；
  * J4 的被积函数 G(s)=phi1*phi2 在 [0, 1/5] 上单峰，峰在 s*=1/10（精确）。
于是"每格取端点极值"给出的是**严格界**（单调性保证最小值/最大值在端点取到），
不需要任何误差分析。

注意：D_k 不含排序约束 u1<=u2<=...（排序已被 1/k! 吸收）。
在积分区域里再加排序会把 J3 算成真值的 1/6、J4 算成 1/24。
（这正是早先 h18rigor.py / h19rigor2.py 出错的地方。）
"""

import math

# e^gamma，double 精度下正确的 16 位
EULER_GAMMA = 0.5772156649015329
TWO_EGAMMA = 2.0 * math.exp(EULER_GAMMA)   # 3.562144836...


def h3(a):
    """J3 的一维被积函数（含 1/3 系数），a in [0, 2/5]"""
    return math.log((0.6 - a) / 0.2) / ((0.8 - a) * (0.2 + a))


def G4(s):
    """J4 的一维被积函数（不含 1/6 系数），s in [0, 1/5]

    端点 s=1/5 处 phi1=0 而 phi2 有界，乘积为 0；用显式返回避免 0/0。
    """
    if s <= 0.0 or s >= 0.2:
        return 0.0
    return (math.log((0.4 - s) / 0.2)
            * math.log((0.2 + s) / 0.2)
            / ((0.6 - s) * (0.4 + s)))


def seg_bounds(f, a, b, n):
    """在 [a,b] 上对 f 用 n 个等距格子，返回 (下界, 上界) 的**未乘系数**积分包围。

    单调性由调用者保证（或分段后局部单调）；单调时每格 min/max 取在端点，
    求和即得严格界。
    """
    h = (b - a) / n
    xs = [a + i * h for i in range(n + 1)]
    vs = [f(t) for t in xs]
    lo = 0.0
    up = 0.0
    for i in range(n):
        u, v = vs[i], vs[i + 1]
        if u < v:
            lo += u
            up += v
        else:
            lo += v
            up += u
    return h * lo, h * up


def main():
    print("=" * 72)
    print("h20rigor3.py -- 严格区间包围（补篇 C 的 C.2-C.4）")
    print("=" * 72)

    # ---------------- J3 ----------------
    print("\n[J3]  (C.1): J3 = (1/3) int_0^{2/5} log((3/5-a)/(1/5)) / ((4/5-a)(1/5+a)) da")
    print("      被积函数在 [0,2/5] 上严格递减（分子递减、分母递增）")
    print(f"{'n':>10} {'下界':>22} {'上界':>22} {'宽度':>12}")
    J3_lo = J3_up = None
    for n in (10 ** 4, 10 ** 5, 10 ** 6, 2 * 10 ** 6):
        lo, up = seg_bounds(h3, 0.0, 0.4, n)
        lo /= 3.0
        up /= 3.0
        print(f"{n:>10} {lo:>22.15f} {up:>22.15f} {up - lo:>12.2e}")
        J3_lo, J3_up = lo, up

    # ---------------- J4 ----------------
    print("\n[J4]  (C.3): J4 = (1/6) int_0^{1/5} phi1(s) phi2(s) ds")
    print("      G=phi1*phi2 单峰，峰在 s*=1/10（精确）；必须分段，否则界极松")
    s_star = 0.1
    print(f"{'n(每段)':>10} {'下界':>22} {'上界':>22} {'宽度':>12}")
    J4_lo = J4_up = None
    for n in (10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, 10 ** 6):
        l1, u1 = seg_bounds(G4, 0.0, s_star, n)
        l2, u2 = seg_bounds(G4, s_star, 0.2, n)
        lo = (l1 + l2) / 6.0
        up = (u1 + u2) / 6.0
        print(f"{n:>10} {lo:>22.15f} {up:>22.15f} {up - lo:>12.2e}")
        J4_lo, J4_up = lo, up

    # ---------------- 汇总 ----------------
    J1 = 1.0
    J2 = math.log(4.0)          # 精确值 ln4
    S_lo = J1 + J2 + J3_lo + J4_lo
    S_up = J1 + J2 + J3_up + J4_up
    P3_lo = J3_lo / S_up        # P3 的下界用 J3 下界 / SumJ 上界
    P3_up = J3_up / S_lo
    F52 = TWO_EGAMMA / 2.5      # = (4/5) e^gamma

    print("\n" + "=" * 72)
    print("严格包围")
    print("=" * 72)
    print(f"  J1 = 1                                     (精确)")
    print(f"  J2 = ln4 = {J2:.15f}             (精确)")
    print(f"  J3 in [{J3_lo:.15f}, {J3_up:.15f}]   宽度 {J3_up - J3_lo:.2e}")
    print(f"  J4 in [{J4_lo:.15f}, {J4_up:.15f}]   宽度 {J4_up - J4_lo:.2e}")
    print(f"  SumJ in [{S_lo:.15f}, {S_up:.15f}]")
    print(f"     5e^-gamma = {5 * math.exp(-EULER_GAMMA):.15f}")
    print(f"  P3 in [{P3_lo:.15f}, {P3_up:.15f}]      宽度 {P3_up - P3_lo:.2e}")
    print(f"  F(5/2) = (4/5)e^gamma = {F52:.15f}   (闭式)")
    print()
    print(f"  P3*F(5/2) in [{P3_lo * F52:.15f}, {P3_up * F52:.15f}]")
    print()
    hi = P3_up * F52
    print(f"  判定: {hi:.12f} < 0.30 ?  {hi < 0.30}")
    print(f"  余量 >= 0.30/{hi:.12f} = {0.30 / hi:.9f}")
    print(f"  绝对差   >= {0.30 - hi:.9f}  (占 {100 * (0.30 - hi) / 0.30:.2f}%)")
    print()


if __name__ == "__main__":
    main()
