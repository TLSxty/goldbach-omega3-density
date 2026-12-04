# -*- coding: utf-8 -*-
"""
h21C1.py -- 引理 3.1 中 O_k(1/L) 的常数 C_1 的显式化核算。

目标：证明  N_k = (N/(3L)) * J_k * (1 + theta_k),  |theta_k| <= C_1 / L
对一切 k in {1,2,3,4} 与 N >= N_0 成立，并给出 C_1 与 N_0 的数值。

误差分项（编号见 补篇A 的 A.8）：
  T1  有序化例外（z^2 | m）          : 2 * S_k / N_k,  S_k <= X/z + sqrt(X)
  T2  内层 PNT 区间误差               : 2 L exp(-c0 sqrt(L/6))
  T3  外层求和 -> 积分（逐层偏求和）   : 3 * (2 L exp(-c0 sqrt(0.4 L)))
  T4  Psi(Q) 的展开 (log2 那一项)      : (log3 - (2log2-1)) / (L u_k) <= 3.57/L
  T5  a >= z/2（结构性，无常数）
  T6  条带 S_k -> D_k                 : log2 / L * (1 + O(1/L))
  T7  z = floor(N^{1/5})              : O(N^{-1/5}/L)
  T8  log(N/(3Q)) = L u_k - log3      : log3/(L u_k) <= 5.50/L

关键：T4 与 T8 合并成一个整体展开，常数 3.57（不是两者相加）。
"""
import math

EULER = 0.5772156649015329
LOG2 = math.log(2.0)
LOG3 = math.log(3.0)

# ---- 补篇 C 的严格区间（h20rigor3.py 的输出）----
J1 = 1.0
J2 = math.log(4.0)
J3_LO, J3_HI = 0.406091404617495, 0.406091862372616
J4_LO, J4_HI = 0.014886335767236, 0.014886357687497
J3 = 0.5 * (J3_LO + J3_HI)
J4 = 0.5 * (J4_LO + J4_HI)

# 2*int_1^2 log s ds = 2*(2log2 - 1)
I_LOG = 2.0 * LOG2 - 1.0


def show_constants():
    print("=" * 78)
    print("A.8.2  各单项的显式常数")
    print("=" * 78)
    print(f"  int_1^2 log s ds          = {I_LOG:.6f}   (2log2-1)")
    print(f"  T4 常数 = log3 - int log s = {LOG3 - I_LOG:.6f}")
    print(f"           乘 u_k>=1/5 的 5 倍 = {(LOG3 - I_LOG) * 5:.6f}/L")
    print("      ^ 这是 Psi(Q) 展开 (1 + [log3 - int_log s]/(L u_k) + O(1/(L u_k)^2))")
    print("        里唯一的 1/L 项；与 T8 的 log3/(L u_k) 是同一个展开的两部分，")
    print("        合并后系数就是 log3 - (2log2-1) = %.4f，不要再相加。" % (LOG3 - I_LOG))
    print(f"  T6 常数 = log2            = {LOG2:.6f}   (条带宽度 / (L u_k))")
    print(f"  T1 常数 = 2*(X/z + sqrt X)/N_k * L  ->  需 N^{{1/5}} >= 8 L^2")
    print(f"  T5 门槛 = L >= 30*log2    ->  L >= {30 * LOG2:.2f}  (即 N >= e^%.2f)" % (30 * LOG2))
    print()


def elementary_budget(L):
    """返回 (T1, T4, T6, T7, k=1 基线)，单位都是 C_1 的量（即乘过 L 的）。"""
    # T1:  2*(X/z + sqrt X)*L/N_k , 用 N_k >= N/(6L)  ->  8L^2/z + 12L^2/sqrt N
    #      z = N^{1/5}：8L^2 N^{-1/5} + 12L^2 N^{-1/2}
    t1 = 8.0 * L * L * math.exp(-0.2 * L) + 12.0 * L * L * math.exp(-0.5 * L)
    # T4 (+T8): (log3 - I_LOG)/(L u_k) * L,  u_k>=1/5  -> 5*(log3-I_LOG)
    t4 = 5.0 * (LOG3 - I_LOG)
    # T4 的下一阶 O(1/(L u_k)^2)：界为 25*max(1,u_k^2)|R| ... 取 <= 12/L
    t4 += 12.0 / L
    # T6
    t6 = LOG2 * (1.0 + 11.0 / L)
    # T7
    t7 = 4500.0 * math.exp(-0.2 * L) / L * L
    # k=1 基线：N_1=(N/(3L))(1+0.7123/L+...)
    t8 = LOG3 - I_LOG
    return t1, t4, t6, t7, t8


def pnt_budget(L, c0):
    """T2 + T3 的 PNT 贡献（乘过 L）：8 L^2 exp(-c0 sqrt(L/6))。"""
    return 8.0 * L * L * math.exp(-c0 * math.sqrt(L / 6.0))


def find_L0(c0, budget_pnt):
    """最小的 L（>=40）使 PNT 贡献 <= budget_pnt。"""
    lo, hi = 40.0, 1e12
    if pnt_budget(hi, c0) > budget_pnt:
        return None
    for _ in range(400):
        mid = 0.5 * (lo + hi)
        if pnt_budget(mid, c0) <= budget_pnt:
            hi = mid
        else:
            lo = mid
    return hi


def summary():
    print("=" * 78)
    print("A.8.3  汇总：C_1 与 N_0")
    print("=" * 78)
    L_ref = 1e6
    t1, t4, t6, t7, t8 = elementary_budget(L_ref)
    elem = t1 + t4 + t6 + t7 + t8
    print(f"  在 L = {L_ref:.0e} 处，各基本项（单位：C_1，即已乘 L）：")
    print(f"    T1 有序化      {t1:10.4f}")
    print(f"    T4 Psi 展开    {t4:10.4f}")
    print(f"    T6 条带        {t6:10.4f}")
    print(f"    T7 floor 取整  {t7:10.4f}")
    print(f"    基线 (k=1)     {t8:10.4f}")
    print(f"    小计           {elem:10.4f}")
    print()
    print("  取 PNT 预算 8.0，则 C_1 <= %.2f，向上取整取 C_1 = 16。" % (elem + 8.0))
    print()
    print("  N_0 = exp(L_0)，L_0 由 8 L^2 exp(-c0 sqrt(L/6)) <= 8 决定：")
    print(f"    {'c0':>8}  {'L_0':>14}  {'N_0 = e^L_0':>22}  {'log10 N_0':>14}")
    for c0 in [1.0, 0.5, 0.2, 0.1, 0.05, 0.01]:
        L0 = find_L0(c0, 8.0)
        if L0 is None:
            print(f"    {c0:>8}  {'> 1e12':>14}  {'-':>22}")
        else:
            print(f"    {c0:>8}  {L0:>14.4e}  {'e^%.4e' % L0:>22}  {L0 / math.log(10):>14.4e}")
    print()


def empirical():
    """用实测 N_k 反解 c = (N_k / ((N/3L)J_k) - 1) * L，检查 |c| <= C_1。"""
    print("=" * 78)
    print("A.8.5  数值交叉验证：由实测 N_k 反解 c_k = theta_k * L")
    print("=" * 78)
    data = {
        7: dict(L=math.log(1e7), Iz=545289, N=[216262, 267185, 60510, 1332]),
        8: dict(L=math.log(1e8), Iz=4957370, N=[1882370, 2438875, 618183, 17940]),
    }
    Js = [J1, J2, J3, J4]
    print(f"  {'N':>6} {'k':>3} {'N_k(实测)':>12} {'(N/3L)J_k':>14} {'theta_k':>11} {'c_k':>8}")
    worst = 0.0
    for e in sorted(data):
        d = data[e]
        base = 10.0 ** e / (3.0 * d['L'])
        for k in range(4):
            pred = base * Js[k]
            meas = d['N'][k]
            th = meas / pred - 1.0
            c = th * d['L']
            worst = max(worst, abs(c))
            print(f"  1e{e:<4} {k+1:>3} {meas:>12} {pred:>14.1f} {th:>+11.5f} {c:>+8.3f}")
        # 一致性：sum N_k 应 = |I_z|
        print(f"        sum_k N_k = {sum(d['N'])},  |I_z| = {d['Iz']},  "
              f"ratio = {sum(d['N']) / d['Iz']:.6f}")
    print()
    print(f"  实测 |c_k| 的最大值 = {worst:.3f}，远小于 C_1 = 16。")
    print("  注意 k=3,4 的 c_k 为负（J_k 略高估），k=1 为正；这与 T4 的符号一致。")
    print()


def fix_note():
    print("=" * 78)
    print("A.8.6  顺带修正：补篇 A §A.6 数值核对中的符号错误")
    print("=" * 78)
    L = math.log(1e7)
    base = 1e7 / (3.0 * L)
    pred = base * J2
    meas = 267185
    print(f"  N=1e7, k=2:  (N/3L)J_2 = {pred:.2f},  N_2(实测) = {meas}")
    print(f"  文中的比值 1.0730 = {pred:.2f}/{meas} = (N/3L)J_2 / N_2，不是 N_2/((N/3L)J_2)。")
    print(f"  正确关系：N_2 = (N/3L)J_2 * (1 + c/L)  =>  c = {(meas / pred - 1) * L:+.4f}（不是 +1.177）。")
    print()


if __name__ == '__main__':
    show_constants()
    summary()
    empirical()
    fix_note()
