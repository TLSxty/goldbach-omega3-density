"""A2 \u8def\u7ebf\u7684\u4e00\u81f4\u7248\uff08\u5168\u90e8\u4e09\u5143\u7ec4\u7edf\u4e00\u7528 theta=4/9\uff09\u5728\u4e09\u4e2a\u5c3a\u5ea6\u4e0a\u7684\u5b9e\u7b97\u6821\u9a8c\u3002
\u4e0d\u7528\u4efb\u4f55\u5047\u8bbe\uff1a\u76f4\u63a5\u7528\u771f\u503c Num \u4e0e\u7cbe\u786e\u7b5b\u8ba1\u6570 |S_y| \u505a\u5bf9\u7167\uff0c\u91cf\u5ea6 = \u7ebf\u6027\u7b5b\u4e0a\u754c\u4e0e\u4e0b\u754c\u4e4b\u6bd4\u3002
\u4e0a\u754c\uff1aNum <= N3 * V1(z) * F(5*theta)\uff08theta=4/9\uff09
\u4e0b\u754c\uff1a|C| >= |I_z| * V1(z) * f(5*theta)
\u6bd4\u503c = [N3/Iz * F] / [f]  \u4e0e  \u771f\u503c Num/|C| \u5bf9\u6bd4
"""
import sys
import numpy as np
sys.path.insert(0, r"D:\goldbach")
from g12lin import build, V_prod

EG = 0.5772156649015329
A2c = 2.0 * np.exp(EG)

_h = 2e-6
_N = int(9.0 / _h) + 4
_u = np.arange(_N) * _h
_Fa = np.zeros(_N); _fa = np.zeros(_N)
_lag = int(round(1.0 / _h))
for i in range(_N):
    ui = _u[i]
    if ui < 1.0:
        _Fa[i] = A2c
    elif ui <= 3.0:
        _Fa[i] = A2c / ui
    if ui <= 2.0:
        _fa[i] = 0.0
    elif ui <= 4.0:
        _fa[i] = A2c * np.log(ui - 1.0) / ui
for i in range(_N):
    ui = _u[i]
    if ui <= 3.0:
        continue
    _Fa[i] = (ui - _h) * _Fa[i-1] / ui
    j = i - _lag
    if j >= 0:
        _Fa[i] += _h * _Fa[j] / ui
for i in range(_N):
    ui = _u[i]
    if ui <= 4.0:
        continue
    _fa[i] = (ui - _h) * _fa[i-1] / ui
    j = i - _lag
    if j >= 0:
        _fa[i] += _h * _fa[j] / ui

def Fv(s):
    return float(np.interp(min(max(s, 0.0), 8.99), _u, _Fa))

def fv(s):
    return float(np.interp(min(max(s, 0.0), 8.99), _u, _fa))


def study(N, z):
    lo = N // 3 + 1
    hi = 2 * N // 3
    LEN = hi - lo + 1
    lo, hi, LEN, rough, ind3, isp, pr = build(N, z)
    Iz = int(rough.sum())
    N3 = int(ind3.sum())
    B = int((rough & isp).sum())
    Num = int((rough & ind3 & isp).sum())
    V1 = V_prod(z, z, N)
    th = 4.0 / 9.0
    s = 5.0 * th
    up = N3 * V1 * Fv(s)
    dn = Iz * V1          # \u5f15\u7406 C\uff1a|C| = |I_z| V1 (1+o(1))\uff0c\u4e0d\u662f\u4e0b\u754c
    print("N=%-10d z=%-4d |I_z|=%-10d N3=%-8d V1=%.6f  s=%.4f F=%.6f f=%.6f"
          % (N, z, Iz, N3, V1, s, Fv(s), fv(s)))
    print("   上限 N3*V1*F = %10.1f | 精确 Num = %8d  界/真 = %.4f"
          % (up, Num, up / Num))
    print("   下限 Iz*V1*f = %10.1f | 精确 |C| = %8d  真/界 = %.4f"
          % (dn, B, B / dn))
    print("   界 Num/|C| <= %.6f  (真值 %.6f)  余量 %.4f  %s"
          % (up / dn, Num / B, 0.30 / (up / dn),
             "PASS" if up / dn < 0.30 else "FAIL"))
    return up / dn, Num / B


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [7]:
        N = 10 ** e
        z = int(N ** 0.2)
        while (z + 1) ** 5 <= N:
            z += 1
        while z ** 5 > N:
            z -= 1
        study(N, z)
        print()
