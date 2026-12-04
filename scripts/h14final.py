"""
h14final.py — 最终常数核算：线性筛上下界组合
  T = T'' - T^(2),  T'' <= N''_3 V1 F(u),  T^(2) >= N^(2)_3 V1 f(u)
  =>  T/|C| <= P3 * [<c>F(u) - (<c>-1)f(u)]
  u = log D / log z, D = N^{1/2}, z = N^{1/5}  =>  u = 5/2
"""
import math

GAMMA = 0.5772156649015329
EG = 2 * math.exp(GAMMA)          # 2e^gamma = 3.5621448...
P3 = 0.144657013684
CBAR = 1.318712

u = 2.5
# 线性筛上界函数 F: 1<=u<=3 时 F(u)=2e^g/u ; 4<=u 用递推
F = EG / u
# 线性筛下界函数 f: 2<=u<=4 时 f(u)=2e^g log(u-1)/u
f = EG * math.log(u - 1) / u

coef = CBAR * F - (CBAR - 1) * f
bound = P3 * coef
print(f"u            = {u}")
print(f"2e^gamma     = {EG:.9f}")
print(f"F(u)         = {F:.9f}")
print(f"f(u)         = {f:.9f}")
print(f"<c>          = {CBAR:.9f}")
print(f"<c>F         = {CBAR*F:.9f}")
print(f"(<c>-1)f     = {(CBAR-1)*f:.9f}")
print(f"系数         = {coef:.9f}")
print(f"P3           = {P3:.9f}")
print(f"界           = {bound:.9f}")
print(f"余量         = {0.30/bound:.6f}")
print()

# 各种组合的对比
print("== 备选组合 ==")
print(f"仅 T''    (无减法):     若系数=<c>F={CBAR*F:.5f}  -> 界 {P3*CBAR*F:.6f} 余量 {0.30/(P3*CBAR*F):.4f}")
print(f"不减 c 只用 F        : 系数={F:.5f}  -> 界 {P3*F:.6f} 余量 {0.30/(P3*F):.4f}")
print(f"理想(无筛损失)       : 系数=1        -> 界 {P3:.6f} 余量 {0.30/P3:.4f}")
print()
print("== 临界 <c> ==")
print(f"若 <c> 可以降到 1，则界 = {P3*F:.6f}（余量 {0.30/(P3*F):.4f}）")
print(f"当前组合下，<c> 的临界值 = {(0.30/P3 + f)/(F - f):.6f}  (实际 {CBAR})")

# 若用 Selberg 上界（D=N^{1/4}，因子 1/(G V1)）替换 F 会怎样：
print()
print("== Selberg 上界因子（D=N^{1/4}）对组合界的影响 ==")
for e, fac in [(7, 1.13082), (10, 1.18515), (14, 1.25268), (18, 1.29240)]:
    cb = CBAR * fac - (CBAR - 1) * f
    print(f"  e={e:>2}  1/(GV1)={fac:.5f}  系数={cb:.5f}  界={P3*cb:.6f}  余量={0.30/(P3*cb):.4f}")
