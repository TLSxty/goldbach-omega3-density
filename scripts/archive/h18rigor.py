"""
h18rigor.py -- J_3, J_4 的严格区间包围 (rigorous enclosure).

被积函数在区域上非负且在每个变量上单调 (分母各因子单调), 故在每个网格单元上
    min f >= 1/ prod(分母各因子的逐单元上界)
    max f <= 1/ prod(分母各因子的逐单元下界)
是严格成立的界. 对两种网格宽度各算一次, 取交集即可得到严格包围.

J_3: u1=1/5+a, u2=1/5+b, u3=3/5-a-b, 排序 a<=b, a+2b<=2/5, a,b>=0
     f = 1/((1/5+a)(1/5+b)(3/5-a-b))
J_4: u1=1/5+a, u2=1/5+b, u3=1/5+c, u4=2/5-a-b-c, 排序 a<=b<=c, a+b+2c<=1/5
     f = 1/((1/5+a)(1/5+b)(1/5+c)(2/5-a-b-c))

用法: python h18rigor.py
"""
import math


def cell_bound_3(a1, a2, b1, b2):
    """返回 (下界, 上界) 严格包围 ∫∫ f da db over [a1,a2]x[b1,b2]."""
    # f = 1/((A)(B)(C)) with A=0.2+a, B=0.2+b, C=0.6-a-b
    # A 增 ⟹ f 减; B 增 ⟹ f 减; C 增 (即 a+b 减) ⟹ f 减
    fmax = 1.0 / ((0.2 + a1) * (0.2 + b1) * (0.6 - a1 - b1))
    fmin = 1.0 / ((0.2 + a2) * (0.2 + b2) * (0.6 - a2 - b2))
    area = (a2 - a1) * (b2 - b1)
    return fmin * area, fmax * area


def J3_enclosure(h):
    # 区域: 0<=a, a<=b, a+2b<=0.4
    # 对 a 扫描; 给定 a, b 从 a 到 (0.4-a)/2
    lo = 0.0
    hi = 0.0
    na = int(math.ceil(0.4 / 3.0 / h))     # a 的最大值 = 0.4/3 (在 a=b 与 a+2b=0.4 交点)
    _a_max = 0.4 / 3.0
    na = int(math.ceil(_a_max / h))
    for i in range(na):
        a1 = i * h
        a2 = min((i + 1) * h, _a_max)
        if a2 <= a1:
            continue
        b_lo = a2                      # b >= a, 用 a2 保证整格都在区域内
        b_hi = (0.4 - a1) / 2.0        # a+2b<=0.4, 用 a1 保证
        if b_hi <= b_lo:
            # 退化: 该 a 条带太窄, 用保守最坏情况(整格按 [a1,a2]x[a1,(0.4-a1)/2])
            b_lo = a1
            b_hi = (0.4 - a1) / 2.0
            if b_hi <= b_lo:
                continue
        nb = int(math.ceil((b_hi - b_lo) / h))
        for j in range(nb):
            b1 = b_lo + j * h
            b2 = min(b_lo + (j + 1) * h, b_hi)
            if b2 <= b1:
                continue
            l, u = cell_bound_3(a1, a2, b1, b2)
            lo += l
            hi += u
    return lo, hi


def cell_bound_4(a1, a2, b1, b2, c1, c2):
    fmax = 1.0 / ((0.2 + a1) * (0.2 + b1) * (0.2 + c1) * (0.4 - a1 - b1 - c1))
    fmin = 1.0 / ((0.2 + a2) * (0.2 + b2) * (0.2 + c2) * (0.4 - a2 - b2 - c2))
    vol = (a2 - a1) * (b2 - b1) * (c2 - c1)
    return fmin * vol, fmax * vol


def J4_enclosure(h):
    # 区域: 0<=a<=b<=c, a+b+2c<=0.2
    _a_max = 0.2 / 4.0                 # a=b=c 与 a+b+2c=0.2 交点: 4a=0.2
    lo = 0.0
    hi = 0.0
    na = int(math.ceil(_a_max / h))
    for i in range(na):
        a1 = i * h
        a2 = min((i + 1) * h, _a_max)
        if a2 <= a1:
            continue
        b_lo = a2
        b_hi = (0.2 - a1) / 3.0        # a+b+2b<=0.2 => b<=(0.2-a)/3 (取 b=c)
        if b_hi <= b_lo:
            b_lo = a1
            b_hi = (0.2 - a1) / 3.0
            if b_hi <= b_lo:
                continue
        nb = int(math.ceil((b_hi - b_lo) / h))
        for j in range(nb):
            b1 = b_lo + j * h
            b2 = min(b_lo + (j + 1) * h, b_hi)
            if b2 <= b1:
                continue
            c_lo = b2
            c_hi = (0.2 - a1 - b1) / 2.0
            if c_hi <= c_lo:
                c_lo = b1
                c_hi = (0.2 - a1 - b1) / 2.0
                if c_hi <= c_lo:
                    continue
            nc = int(math.ceil((c_hi - c_lo) / h))
            for k in range(nc):
                c1 = c_lo + k * h
                c2 = min(c_lo + (k + 1) * h, c_hi)
                if c2 <= c1:
                    continue
                l, u = cell_bound_4(a1, a2, b1, b2, c1, c2)
                lo += l
                hi += u
    return lo, hi


if __name__ == "__main__":
    print("=" * 66)
    print("J_3 = (1/3!) * int_{u_i>=1/5, sum=1} du1du2/(u1u2u3)")
    print("     = int_{0<=a<=b, a+2b<=2/5} da db/((1/5+a)(1/5+b)(3/5-a-b))")
    print("=" * 66)
    res3 = []
    for h in (2e-3, 1e-3, 5e-4):
        lo, hi = J3_enclosure(h)
        res3.append((h, lo, hi))
        print(f"  h={h:g}:  [{lo:.10f}, {hi:.10f}]  宽度 {hi-lo:.2e}")
    LO3 = max(r[1] for r in res3)
    HI3 = min(r[2] for r in res3)
    print(f"\n  交集(严格包围): [{LO3:.10f}, {HI3:.10f}]  宽度 {HI3-LO3:.2e}")
    print(f"  参考值 0.4060916335   相对宽度 {(HI3-LO3)/((HI3+LO3)/2):.2e}")

    print()
    print("=" * 66)
    print("J_4 = (1/4!) * int du1du2du3/(u1u2u3u4)")
    print("     = int_{0<=a<=b<=c, a+b+2c<=1/5} da db dc/((1/5+a)(1/5+b)(1/5+c)(2/5-a-b-c))")
    print("=" * 66)
    res4 = []
    for h in (8e-3, 4e-3, 2e-3):
        lo, hi = J4_enclosure(h)
        res4.append((h, lo, hi))
        print(f"  h={h:g}:  [{lo:.10f}, {hi:.10f}]  宽度 {hi-lo:.2e}")
    LO4 = max(r[1] for r in res4)
    HI4 = min(r[2] for r in res4)
    print(f"\n  交集(严格包围): [{LO4:.10f}, {HI4:.10f}]  宽度 {HI4-LO4:.2e}")
    print(f"  参考值 0.0148863467   相对宽度 {(HI4-LO4)/((HI4+LO4)/2):.2e}")

    print()
    print("=" * 66)
    print("P_3 = J_3 / (J_1+J_2+J_3+J_4),  J_1=1, J_2=ln4")
    print("=" * 66)
    J1 = 1.0
    J2 = math.log(4.0)
    for name, (l3, h3, l4, h4) in [
            ("下界 (取 J_3,J_4 最小)", (LO3, HI3, LO4, HI4)),
            ("上界 (取 J_3,J_4 最大)", (LO3, HI3, LO4, HI4))]:
        pass
    S_lo = J1 + J2 + LO3 + LO4
    S_hi = J1 + J2 + HI3 + HI4
    P_lo = LO3 / S_hi       # 分子最小, 分母最大 => 最小
    P_hi = HI3 / S_lo       # 分子最大, 分母最小 => 最大
    print(f"  SumJ in [{S_lo:.10f}, {S_hi:.10f}]")
    print(f"  P_3  in [{P_lo:.12f}, {P_hi:.12f}]   宽度 {P_hi-P_lo:.2e}")
    print(f"  0.30/P_3 in [{0.30/P_hi:.9f}, {0.30/P_lo:.9f}]")
    print()
    print(f"  F(5/2) = 2e^gamma/2.5 = {2*math.exp(0.5772156649015329)/2.5:.9f}")
    F = 2 * math.exp(0.5772156649015329) / 2.5
    print(f"  上界 P_3*F(5/2) in [{P_lo*F:.9f}, {P_hi*F:.9f}]")
    print(f"  余量 0.30/(P_3 F) in [{0.30/(P_hi*F):.6f}, {0.30/(P_lo*F):.6f}]")
    print(f"  与 0.30 的差距: {0.30 - P_hi*F:.6f}  (占 0.30 的 "
          f"{(0.30-P_hi*F)/0.30*100:.2f}%)")
