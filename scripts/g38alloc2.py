"""\u03b8 \u5206\u914d\u7684\u66f4\u6b63\u7248\uff1a\u6bcf\u6761\u8def\u7ebf\u7684\u5c42\u7ea7\u53ea\u80fd\u53d6\u5230\u300c\u5f85\u6570\u533a\u95f4\u957f\u5ea6\u300d\u7684\u5206\u6570\u6b21\u5e42\u3002
  \u56fa\u5b9a q1 (\u6700\u5c0f)  \u2192 \u5269 q2q3 \u533a\u95f4\u957f N^{1-u1}\uff1aBV \u7ed9 (1-u1)/2\uff1b\u03c4\u8328\u7ea7 2/3 \u7ed9 (2/3)(1-u1)
  \u56fa\u5b9a q3 (\u6700\u5927)  \u2192 \u5269 q1q2 \u533a\u95f4\u957f N^{1-u3}\uff1aBV \u7ed9 (1-u3)/2\uff1bBFI 4/7 \u7ed9 (4/7)(1-u3)
  \u56fa\u5b9a q1,q2      \u2192 \u5269 q3   \u533a\u95f4\u957f N^{u3}\uff1aBV \u53ea\u80fd\u7ed9 u3/2\uff08\u5355\u4e2a\u7d20\u6570\uff0cBFI \u4e0d\u9002\u7528\uff09
\u6743\u91cd prod du_i/(u1u2u3)\uff0c\u533a\u57df u_i>=1/5, sum=1, u1<=u2<=u3\u3002
"""
import numpy as np

EG = 0.5772156649015329
A2c = 2.0 * np.exp(EG)

_h = 2e-6
_UM = 9.0
_N = int(_UM / _h) + 4
_u = np.arange(_N) * _h
_Fa = np.zeros(_N)
_lag = int(round(1.0 / _h))
for i in range(_N):
    ui = _u[i]
    if ui < 1.0:
        _Fa[i] = A2c
    elif ui <= 3.0:
        _Fa[i] = A2c / ui
for i in range(_N):
    if _u[i] <= 3.0:
        continue
    j = i - _lag
    if j < 0:
        continue
    _Fa[i] = (_u[i-1] * _Fa[i-1] + _h * _Fa[j]) / _u[i]

def Fv(s):
    return float(np.interp(min(max(s, 0.0), _UM), _u, _Fa))

P3 = 0.405956 / 2.807073

rules = {
    "A1  BV  on (q2,q3)          (1-u1)/2":      lambda a, b, c: (1.0 - a) / 2.0,
    "A2  tau2 on (q2,q3)       (2/3)(1-u1)":     lambda a, b, c: (2.0/3.0) * (1.0 - a),
    "B1  BFI on (q1,q2)        (4/7)(1-u3)":     lambda a, b, c: (4.0/7.0) * (1.0 - c),
    "B2  BV  on (q1,q2)          (1-u3)/2":      lambda a, b, c: (1.0 - c) / 2.0,
    "C   BV  on q3 alone          u3/2":         lambda a, b, c: c / 2.0,
    "MAX of all five":                            lambda a, b, c: max((1.0-a)/2.0, (2.0/3.0)*(1.0-a),
                                                                  (4.0/7.0)*(1.0-c), (1.0-c)/2.0, c/2.0),
}

M, K = 3000, 2000
d1 = 0.8 / M
xs = (np.arange(M) + 0.5) * d1

tot = 0.0
acc = {k: 0.0 for k in rules}
for a in xs:
    if a < 0.2:
        continue
    lo, hi = max(0.2, a), min(1.0 - a - 0.2, 0.8 - a)
    if hi <= lo:
        continue
    bs = lo + (np.arange(K) + 0.5) * (hi - lo) / K
    d2 = (hi - lo) / K
    u3 = 1.0 - a - bs
    ok = (bs >= 0.2) & (u3 >= 0.2) & (bs <= u3)
    w = np.where(ok, d1 * d2 / (a * bs * u3), 0.0)
    tot += w.sum()
    for name, f in rules.items():
        th = np.array([f(a, b, c) for b, c in zip(bs[ok], u3[ok])])
        acc[name] += float(np.sum(w[ok] * np.array([Fv(5.0 * t) for t in th])))

print("sorted-region integral = %.6f   (J3 = 0.406058)" % tot)
print("\n%-42s %10s %10s %8s %s" % ("route", "<F(5th)>", "P3<F>", "margin", "verdict"))
for name in rules:
    avg = acc[name] / tot
    r = P3 * avg
    print("%-42s %10.6f %10.6f %8.4f %s"
          % (name, avg, r, 0.30 / r, "PASS" if r < 0.30 else "FAIL"))

# \u6700\u574f\u60c5\u5f62\uff1a\u5168\u533a\u57df\u7edf\u4e00\u7528\u6700\u5c0f\u53ef\u7528\u5c42\u7ea7
th_min_A2 = (2.0/3.0) * (1.0 - 1.0/3.0)
print("\nA2 \u7684\u6700\u574f\u60c5\u5f62 (u1=1/3): theta = %.4f, s = %.4f, F = %.6f, P3*F = %.6f, margin %.4f"
      % (th_min_A2, 5*th_min_A2, Fv(5*th_min_A2), P3*Fv(5*th_min_A2), 0.30/(P3*Fv(5*th_min_A2))))
print("P3 = %.8f   F(5/3)=%.6f  F(2)=%.6f  F(2.5)=%.6f  \u4e34\u754c F = %.6f"
      % (P3, Fv(5.0/3.0), Fv(2.0), Fv(2.5), 0.30/P3))
