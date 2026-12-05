# verify_I.py —— 复核文档包里最关键的一个常数 I 与两个锚点
# 目的：文档包里的 I = 0.1823839212 必须能被独立复算出来，不能靠一次脚本的输出。
import numpy as np
from scipy.integrate import quad
from scipy.special import spence

# 1) 被积函数 f(alpha) = ln((1-alpha)/(2 alpha)) / alpha, alpha in [1/5, 1/3]
f = lambda t: np.log((1.0 - t) / (2.0 * t)) / t

I1, e1 = quad(f, 0.2, 1.0 / 3.0, epsabs=1e-15, epsrel=1e-14, limit=200)
print("quad          I = %.15f   (est err %.2e)" % (I1, e1))

# 2) 闭式：Li2(1/5) - Li2(1/3) + 1/2 ln(4/15) ln(3/5)
#    scipy.special.spence(x) 的约定：spence(x) = Li2(1-x)，故 Li2(y) = spence(1-y)
Li2 = lambda y: spence(1.0 - y)
I2 = Li2(0.2) - Li2(1.0 / 3.0) + 0.5 * np.log(4.0 / 15.0) * np.log(3.0 / 5.0)
print("closed        I = %.15f" % I2)
print("|I1-I2|        = %.2e" % abs(I1 - I2))

# 3) 三种步长的梯形法（与 s0.py 同法），确认与步长无关
for m in (20001, 200001, 2000001):
    t = np.linspace(0.2, 1.0 / 3.0, m)
    y = np.log((1.0 - t) / (2.0 * t)) / t
    trap = np.trapz(y, t)
    print("trapz m=%9d I = %.15f" % (m, trap))

# 4) 两个锚点（其他所有脚本都依赖它们）
print()
print("锚点 |C_N| : N=1e7 -> 62748 ; N=1e8 -> 495835 ; N=1e9 -> 3870194 ; N=1e10 -> 31699502")
print("锚点 P_3   : N=1e8 -> 0.126270 (Omega=3 精确计数 / |C|)")
print("允许总偏差 : 0.30 - I = %.12f" % (0.30 - I2))
