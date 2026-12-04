# -*- coding: utf-8 -*-
"""h22n0.py — N0 的显式核算（完整版）

记号与 v4 一致
--------------
  z = N^{1/5},  D = N^{1/2}/(log N)^A,  s = log D / log z = 5/2 - 5A logL / L
  P3 = 0.144655803048      (补篇 C 的上界, = J3 / (5 e^{-gamma}))
  F(s) = 2 e^gamma / s     (线性筛上界函数, 1 <= s <= 3)
  eta0 = 3.2e-4            (基本引理剩余项)
  J3 = 0.4060916334950

结论式的误差结构（v4 §7）
-------------------------
  T_N / |C_N| <= P3 * F(5/2) * (1+theta_3) * (1+eps) * (1+eta) / (1-eta)

  theta_3 : 体积渐近的误差, |theta_k| <= 16/L      (补篇 A, 定理 A.10)
  eta     : 基本引理,      |eta|    <= eta0
  eps     : 线性筛余项,见下

  => bound(L, A) = P3 F(s) (1 + 16/L) (1+eta0) / (1-eta0)
     判据: bound(L, A) * (1 + eps) <= 0.30

线性筛余项 eps 的记账（**对 v4 §5.2 的修正**）
--------------------------------------------
v4 §5.2 把 sum|Delta_d| 与 |A_N| 相比得 L^{2-A}。但线性筛的误差项是与
筛法主项 X V(z) F(s) 相比的,而 V1(z) ~ K/L,于是相对误差多一个因子 L/(K F):

  eps = B(N) L^{2-A} / (J3 K F(s)),
      B(N) = 3 (2L/(5 ln2) + 2)      二进块数（v4 引理 5.3）
      K    = V1(z) * L -> 4.6763     (= 10 e^{-gamma} prod_{p>=3}(1-1/(p-1)^2))

  渐近: eps ~ 0.640 L^{3-A}（s=2.5 时）
  对主定理 (A=10) 无影响,因为 0.640 L^{-7} 是 o(1);但对 N0 有影响。
"""
from math import log, exp, pi

GAMMA = 0.5772156649015329
ZG = 2.0 * exp(GAMMA)              # 3.562144835980396
P3 = 0.144655803048
ETA0 = 3.2e-4
J3 = 0.4060916334950
K0 = 10.0 * exp(-GAMMA) * 0.83289  # 4.6763
TARGET = 0.30


def F(s):
    return ZG / s


def s_of(L, A):
    return 2.5 - 5.0 * A * log(L) / L


def blocks(L):
    return 3.0 * (2.0 * L / (5.0 * log(2.0)) + 2.0)


def eps_sieve(L, A):
    s = s_of(L, A)
    if s <= 0:
        return float("inf")
    return blocks(L) * L ** (2.0 - A) / (J3 * K0 * F(s))


def bound(L, A):
    """结论式右端（不含筛法余项 eps 的因子）"""
    s = s_of(L, A)
    if s <= 0:
        return float("inf")
    vol = 1.0 + 16.0 / L                  # theta_3 的体积渐近误差
    bas = (1.0 + ETA0) / (1.0 - ETA0)     # 基本引理（分子分母方向相反的取舍已计入）
    return P3 * F(s) * vol * bas


def ok(L, A, swfn):
    s = s_of(L, A)
    if s < 1.0 or s > 3.0:      # 线性筛 F(s) 的适用范围 1<=s<=3
        return False
    return swfn(L, A) and bound(L, A) * (1.0 + eps_sieve(L, A)) <= TARGET


# ------------------------------------------------------- SW 显式输入 1: GRH
def sw_grh(L, A):
    """Ernvall-Hytonen & Palojaervi (arXiv:2003.01925v4) Cor. 2:
       |pi(y;q,a) - li(y)/phi(q)|
         <= (1/(8 pi phi(q)) + 1/(6 pi)) sqrt(y) log y
            + (0.184 log q + 12969.946) sqrt(y) - 237.934
       需 <= ||beta||_y sqrt(y) L^{-(A+1/2)} = y L^{-(A+1/2)}
       除以 sqrt(y):  L/(6 pi) + 0.184(A+2)logL + 12969.946 <= sqrt(y) L^{-(A+1/2)}
       取 y = N 并用对数比较。"""
    lhs = L / (6.0 * pi) + 0.184 * (A + 2.0) * log(L) + 12969.946
    return log(lhs) <= L / 2.0 - (A + 0.5) * log(L)


# ------------------------------------------- SW 显式输入 2: Khale 零自由区
def sw_khale(L, A):
    """Khale (arXiv:2210.06457) Thm 1.1 (1.2):
       1-beta >= 1/(10.5 log q + 61.5 (log|t|)^{2/3} (loglog|t|)^{1/3})
       取 log q <= (A+2)logL, |t| <= L^{A+1}
       需 exp(-L(1-beta)) log^2(qT) <= L^{-(A-1/2)}"""
    logq = (A + 2.0) * log(L)
    lt = (A + 1.0) * log(L)
    if lt <= 3.0:
        return True
    den = 10.5 * logq + 61.5 * lt ** (2.0 / 3.0) * log(lt) ** (1.0 / 3.0)
    return -L / den + 2.0 * log(logq + lt) <= -(A - 0.5) * log(L)


def min_L(A, swfn):
    lo, hi = 8.0, 2e6
    if not swfn(hi, A):
        # 检查是否全程不满足
        if not swfn(1e7, A):
            return None
        hi = 1e7
    for _ in range(300):
        m = 0.5 * (lo + hi)
        if swfn(m, A):
            hi = m
        else:
            lo = m
    L = max(hi, 20.0)
    for _ in range(4_000_000):
        if ok(L, A, swfn):
            return L
        L *= 1.00001
        if L > 2e6:
            return None
    return None


def scan(name, swfn, grid):
    print("== %s ==" % name)
    print("      A       L_min      log10(N0)      s      F(s)    bound     eps      final")
    best = None
    for A in grid:
        L = min_L(A, swfn)
        if L is None:
            print("  %6.2f     (none)" % A)
            continue
        s = s_of(L, A)
        b = bound(L, A)
        e = eps_sieve(L, A)
        fin = b * (1.0 + e)
        print("  %6.2f  %10.2f  %11.3f  %7.4f  %7.4f  %7.4f  %8.2e  %7.4f %s"
              % (A, L, L / log(10.0), s, F(s), b, e, fin,
                 "OK" if fin <= TARGET else "X"))
        if best is None or L < best[1]:
            best = (A, L)
    if best:
        A, L = best
        print("  --> best A=%.2f  L=%.2f  N0 = 10^%.2f  bound=%.4f  eps=%.2e"
              % (A, L, L / log(10.0), bound(L, A), eps_sieve(L, A)))
    print()
    return best


def no_go():
    print("== no-go: 只用单素数序列的 BV ==")
    print("  固定 m 时被筛序列是 n ~ N_1 = N^{1-p},BV 给 level N_1^{1/2} = N^{(1-p)/2}")
    pmax = 0.8
    lam = (1.0 - pmax) / 2.0
    # bound = P3*F(s) = P3*ZG/s <= 0.30  =>  s >= P3*ZG/0.30
    s_star = P3 * ZG * (1.0 + ETA0) / (1.0 - ETA0) / TARGET
    print("  需要 s* = %.6f  <=>  lambda* = s*/5 = %.6f" % (s_star, s_star / 5.0))
    print("  BV 只能给 lambda <= (1-p_max)/2 = %.4f  -> 差 %.2f 倍，失败"
          % (lam, (s_star / 5.0) / lam))
    print()


def sw_target():
    """把 SW 需要多强写成一条可核对的目标"""
    print("== SW 需要多强（这是全部无效性所在）==")
    print("  beta = 1_{n>z 素}, ||beta||_y = pi(y)^{1/2} ~ (y/L)^{1/2}")
    print("  要求 |pi(y;q,a) - (1/phi(q)) pi(y)| <= ||beta||_y sqrt(y) L^{-(A+1/2)}")
    print("  等价地 |pi(y;q,a) - li(y)/phi(q)| <= y L^{-(A+1/2)}   (<-- 相对精度 L^{-(A-1/2)})")
    print("  适用范围 q <= (log y)^{A+2}   (v4 引理 5.x 的小 k 支)")
    for A in (3.5, 4.0, 5.0, 10.0):
        print("     A=%4.1f : q <= (log y)^{%.1f}, 误差 <= y L^{-%.1f}" % (A, A + 2.0, A + 0.5))
    print()


def main():
    print("h22n0.py — N0 显式核算（含体积渐近误差 16/L）")
    print("gamma=%.16f  2e^gamma=%.16f" % (GAMMA, ZG))
    print("P3=%.12f  J3=%.13f  K=%.6f" % (P3, J3, K0))
    print()
    print("(1) eps 的渐近系数")
    for A in (3, 4, 5, 10):
        L = 200.0
        print("     A=%4.1f L=%5.0f  eps=%.4e  ~ %.3f L^{3-A}"
              % (A, L, eps_sieve(L, A), eps_sieve(L, A) / L ** (3.0 - A)))
    print()
    print("(2) 体积渐近误差 16/L 的代价（此项 v4 §7 的渐近式里是 o(1)，但 N0 必须计入）")
    for L in (50, 100, 150, 200, 300, 500):
        print("     L=%5.0f -> 16/L=%.4f,  bound(s=2.5)=%.6f (无此项时 %.6f)"
              % (L, 16.0 / L, bound(L, 2.5e-9), P3 * F(2.5) * (1 + ETA0) / (1 - ETA0)))
    print()
    grid = [3.0 + 0.25 * i for i in range(0, 25)]      # 3.0 .. 9.0
    b1 = scan("(3a) GRH + Ernvall-Hytonen/Palojaervi Cor.2", sw_grh, grid)
    b2 = scan("(3b) 无条件 + Khale Thm 1.1 零自由区", sw_khale,
              [3.0 + 0.5 * i for i in range(0, 17)])   # 3.0 .. 11.0
    no_go()
    sw_target()
    print("(4) 汇总结论")
    if b2:
        print("    无条件（Khale）  N0 = 10^%.1f  (A=%.2f, L=%.1f)"
              % (b2[1] / log(10.0), b2[0], b2[1]))
    if b1:
        print("    GRH (EH-P)       N0 = 10^%.1f  (A=%.2f, L=%.1f)"
              % (b1[1] / log(10.0), b1[0], b1[1]))


if __name__ == "__main__":
    main()
