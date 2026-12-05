"""
h11c.py — 解析/数值计算 <c> = 1 + P(u2 >= 1/3)，从而得到新的上界常数
    P3'' = <c> * P3
并与 0.30 比较。

区域（升序 q1<=q2<=q3，u_i = log q_i / log N，sum u_i = 1，u_i >= 1/5）：
    u1 = 0.2 + a, u2 = 0.2 + b, u3 = 0.6 - a - b
    a <= b, a + 2b <= 0.4, a,b >= 0
c(u) = 1 + [u2 >= 1/3] = 1 + [b >= 2/15]
被积：1/(u1 u2 u3)
J3     = (1/3!) ∫ 1/(u1u2u3)
J3''   = (1/3!) ∫ c(u)/(u1u2u3)
<c>    = J3''/J3
若 lim N3/|I_z| = P3 = J3/SigmaJ，则 lim N3''/|I_z| = <c> * P3
"""
import numpy as np

GAMMA = 0.5772156649015329

# ---- 已知常数（b249 / g56Jfix.py 定稿）----
J1 = 1.0
J2 = 1.386294361120
J3_known = 0.406091633495
J4_known = 0.014886346728
SUMJ = J1 + J2 + J3_known + J4_known
P3 = J3_known / SUMJ
print(f"J = [{J1:.12f}, {J2:.12f}, {J3_known:.12f}, {J4_known:.12f}]")
print(f"SumJ = {SUMJ:.12f}   (5e^-gamma = {5*np.exp(-GAMMA):.12f})")
print(f"P3   = J3/SumJ = {P3:.12f}")
print(f"P2   = {J2/SUMJ:.12f}   P1 = {J1/SUMJ:.12f}   P4 = {J4_known/SUMJ:.12f}")


def simp2(f, a, b, n):
    """二维 Simpson：积分域由 (a,b) 给出的参数化 —— 这里用嵌套一维"""
    xs = np.linspace(a, b, n + 1)
    h = (b - a) / n
    s = 0.0
    for i, x in enumerate(xs):
        w = 1 if i in (0, n) else (4 if i % 2 else 2)
        s += w * f(x)
    return s * h / 3.0


def integrand(b, with_c):
    """对给定 b，积掉 a ∈ [0, min(b, 0.4-2b)]；返回 ∫ 1/((0.2+a)(0.2+b)(0.6-a-b)) da"""
    amax = min(b, 0.4 - 2 * b)
    if amax <= 0:
        return 0.0
    n = 2000
    xs = np.linspace(0.0, amax, n + 1)
    h = amax / n
    v = 1.0 / ((0.2 + xs) * (0.2 + b) * (0.6 - xs - b))
    w = np.ones(n + 1); w[1:-1:2] = 4; w[2:-1:2] = 2
    val = (v * w).sum() * h / 3.0
    if with_c and b >= 2.0 / 15.0:
        return 2.0 * val      # c = 2
    return val


def J3_num(with_c, M=4000):
    # b 的范围：a<=b 且 a+2b<=0.4 且 a>=0
    # b 最小 0（a=0），最大：a=0, 2b<=0.4 -> b<=0.2；但 a<=b 要求 b>=0
    bs = np.linspace(0.0, 0.2, M + 1)
    h = 0.2 / M
    vals = np.array([integrand(b, with_c) for b in bs])
    w = np.ones(M + 1); w[1:-1:2] = 4; w[2:-1:2] = 2
    return (vals * w).sum() * h / 3.0 / 6.0     # 1/3!


J3n = J3_num(False)
J3pp = J3_num(True)
print(f"\n[数值] J3(直接积分) = {J3n:.10f}   已知 {J3_known:.10f}   相对差 {abs(J3n-J3_known)/J3_known:.2e}")
print(f"[数值] J3'' = {J3pp:.10f}   J3''/J3 = {J3pp/J3n:.6f}   -> <c> = {J3pp/J3n:.6f}")


# ---- 解析：<c> - 1 = P(u2>=1/3) = [∫_{b>=2/15}] / [∫_{所有 b}] ----
def mass(blo, bhi, M=20000):
    bs = np.linspace(blo, bhi, M + 1)
    h = (bhi - blo) / M
    vals = np.array([integrand(b, False) for b in bs])
    w = np.ones(M + 1); w[1:-1:2] = 4; w[2:-1:2] = 2
    return (vals * w).sum() * h / 3.0


tot = mass(0.0, 0.2)
part = mass(2.0 / 15.0, 0.2)
print(f"\n[解析] 总质量 = {tot:.10f}    b>=2/15 质量 = {part:.10f}    比 = {part/tot:.6f}")
print(f"<c> = 1 + {part/tot:.6f} = {1+part/tot:.6f}")

cbar = 1 + part / tot
P3pp = cbar * P3
print(f"\n===== 最终上界 =====")
print(f"<c>          = {cbar:.6f}")
print(f"P3           = {P3:.6f}")
print(f"P3'' = <c>*P3 = {P3pp:.6f}")
print(f"目标 0.30    ->  余量 = {0.30/P3pp:.4f}")
print(f"临界 <c> = 0.30/P3 = {0.30/P3:.6f}   (实际 {cbar:.6f}, 余量 {0.30/P3/cbar:.4f})")
