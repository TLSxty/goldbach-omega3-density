"""最终定理的数值核验：F(5)/f(5) 口径，以及两个尺度的实算比值。"""
import numpy as np

EG = 0.5772156649015329
A2 = 2.0 * np.exp(EG)

def build(maxu=8.0, h=2e-6):
    N = int(maxu / h) + 4
    u = np.arange(N) * h
    lag = int(round(1.0 / h))
    F = np.zeros(N); f = np.zeros(N)
    for i in range(N):
        ui = u[i]
        if ui < 1.0:
            F[i] = A2
        elif ui <= 3.0:
            F[i] = A2 / ui
        if ui <= 2.0:
            f[i] = 0.0
        elif ui <= 4.0:
            f[i] = A2 * np.log(ui - 1.0) / ui
    for i in range(N):
        ui = u[i]
        j = i - lag
        if j < 0:
            continue
        if ui > 3.0:
            F[i] = (u[i-1]*F[i-1] + h*F[j]) / ui
        if ui > 4.0:
            f[i] = (u[i-1]*f[i-1] + h*f[j]) / ui
    return u, F, f

u, F, f = build()
def at(arr, s):
    return float(np.interp(s, u, arr))

print("=== 线性筛函数（Rosser-Iwaniec，dim 1）===")
for s in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0]:
    fv = at(f, s)
    rr = ("%.6f" % (at(F, s)/fv)) if fv > 1e-12 else "  inf "
    print("  s=%.1f  F=%.6f  f=%.6f  F/f=%s" % (s, at(F, s), fv, rr))

F5, f5 = at(F, 5.0), at(f, 5.0)
print("\n  闭式校验 F(4)=%.7f  应为 %.7f" % (at(F,4.0), A2*(1+np.log(1.5))/4))
print("  闭式校验 f(4)=%.7f  应为 %.7f" % (at(f,4.0), A2*np.log(3.0)/4))

P3 = 0.405956 / 2.807073
print("\n=== 最终界 ===")
print("  P3 = %.8f" % P3)
print("  F(5)=%.7f  f(5)=%.7f  F/f=%.7f" % (F5, f5, F5/f5))
print("  界 = P3*F(5)/f(5) = %.6f   余量 = %.4f" % (P3*F5/f5, 0.30/(P3*F5/f5)))

print("\n=== 两个尺度的实算 ===")
# N=1e7: |I_z|=545289  N3=60510  V1=0.290527  |C|=158418  Num=17515
# N=1e8: |I_z|=4957370 N3=618183 V1=0.263290 |C|=1305242 Num=162830
for (Nm, Iz, N3, V1, Cn, Num) in [
    ("1e7", 545289, 60510, 0.290527, 158418, 17515),
    ("1e8", 4957370, 618183, 0.263290, 1305242, 162830)]:
    r3 = N3/Iz
    upper = N3*V1*F5
    lower = Iz*V1*f5
    print("  N=%s  N3/Iz=%.6f  真值 Num/|C|=%.6f" % (Nm, r3, Num/Cn))
    print("      上界 Num<=N3*V1*F(5)=%.1f  (实测 Num=%d, 比值 %.4f)"
          % (upper, Num, upper/Num))
    print("      下界 |C|>=|Iz|*V1*f(5)=%.1f (实测 %d, 比值 %.4f)"
          % (lower, Cn, lower/Cn))
    print("      => Num/|C| <= %.6f   余量 %.4f" % (upper/lower, 0.30/(upper/lower)))
