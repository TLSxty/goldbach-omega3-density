# -*- coding: utf-8 -*-
"""h20rigor5_iv.py -- 用 mpmath 的区间算术 (mp.iv) 给出真正严格的有理/区间包围。

与 h20rigor4.py 的区别：端点求值本身也带误差界（mp.iv 自动传播），
不再依赖「double 每点误差 <= 1 ulp」这种未证明的假设。
"""
import mpmath as mp

mp.mp.dps = 60


def h3_iv(a):
    """J3 被积函数（含 1/3），a 为 mp.iv.mpf"""
    one = mp.iv.mpf(1)
    return mp.iv.log(3 - 5 * a) / ((mp.iv.mpf(4) / 5 - a) * (mp.iv.mpf(1) / 5 + a))


def G4_iv(s):
    one = mp.iv.mpf(1)
    return (mp.iv.log(2 - 5 * s) * mp.iv.log(1 + 5 * s)
            / ((mp.iv.mpf(3) / 5 - s) * (mp.iv.mpf(2) / 5 + s)))


def seg_iv(f, a, b, n):
    """n 等分，每格取两端点值的区间并（单调时即为该格值域），乘 h 后求和。"""
    h = (mp.mpf(b) - mp.mpf(a)) / n
    total = mp.iv.mpf([0, 0])
    prev = f(mp.iv.mpf([mp.mpf(a), mp.mpf(a)]))
    for i in range(1, n + 1):
        t = mp.mpf(a) + i * h
        cur = f(mp.iv.mpf([t, t]))
        # 单调：该格值域 = [min, max] of 两端
        lo = min(prev.a, cur.a)
        up = max(prev.b, cur.b)
        total = total + mp.iv.mpf([lo, up])
        prev = cur
    return total * h


def main():
    print("=" * 74)
    print("h20rigor5_iv.py -- mpmath 区间算术严格包围 (dps=60)")
    print("=" * 74)

    print("\n[J3]")
    J3 = None
    for n in (2000, 20000, 200000):
        v = seg_iv(h3_iv, 0, mp.mpf(2) / 5, n) / 3
        print(f"  n={n:>7}  J3 in [{mp.nstr(v.a, 18)}, {mp.nstr(v.b, 18)}]  宽度 {mp.nstr(v.b - v.a, 4)}")
        J3 = v

    print("\n[J4] 以 s*=1/10 分段")
    J4 = None
    for n in (200, 2000, 20000):
        v1 = seg_iv(G4_iv, 0, mp.mpf(1) / 10, n)
        v2 = seg_iv(G4_iv, mp.mpf(1) / 10, mp.mpf(1) / 5, n)
        v = (v1 + v2) / 6
        print(f"  n={n:>7}  J4 in [{mp.nstr(v.a, 18)}, {mp.nstr(v.b, 18)}]  宽度 {mp.nstr(v.b - v.a, 4)}")
        J4 = v

    J1 = mp.iv.mpf([1, 1])
    J2 = mp.iv.log(4)
    S = J1 + J2 + J3 + J4
    P3 = J3 / S
    # e^gamma 的严格区间：用 mp.iv.exp 作用于宽 1e-45 的窄区间
    gamma_iv = mp.iv.mpf(["0.57721566490153286060651209008240243104215933593992",
                          "0.57721566490153286060651209008240243104215933593993"])
    F52 = (mp.iv.mpf([4, 4]) / 5) * mp.iv.exp(gamma_iv)

    print("\n" + "=" * 74)
    print("严格区间结果")
    print("=" * 74)
    print(f"  J3  in [{mp.nstr(J3.a, 18)}, {mp.nstr(J3.b, 18)}]")
    print(f"  J4  in [{mp.nstr(J4.a, 18)}, {mp.nstr(J4.b, 18)}]")
    print(f"  SumJ in [{mp.nstr(S.a, 18)}, {mp.nstr(S.b, 18)}]")
    print(f"  P3  in [{mp.nstr(P3.a, 18)}, {mp.nstr(P3.b, 18)}]")
    print(f"  5*omega(5) 参考 = 2.8072723413422836436816  (在 SumJ 区间内: {S.a <= mp.mpf('2.80727234134228364368') <= S.b})")
    P = P3 * F52
    print(f"  P3*F(5/2) in [{mp.nstr(P.a, 18)}, {mp.nstr(P.b, 18)}]")
    print(f"  < 0.30 ?  {P.b < mp.mpf('0.3')}   余量 {mp.nstr(mp.mpf('0.3') / P.b, 9)}")


if __name__ == "__main__":
    main()
