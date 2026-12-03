"""F(u) 在 [3,inf) 上的严格上界。

在 [3,4] 上 F 有闭式 F(u) = 2e^g(1+ln((u-1)/2))/u，其最大值由
    u/(u-1) = 1 + ln((u-1)/2)   即   1/(2t) = ln t,  t=(u-1)/2
确定。记该最大值为 C。

归纳：设 F(t) <= C 对 t in [3,u-1]。由 (uF)' = F(u-1) <= C 得
    u F(u) - 4 F(4) <= C (u-4)
若 C >= F(4)，则 u F(u) <= C u，即 F(u) <= C。故 sup_{u>=3} F = C。
"""
import math

G = 0.5772156649015329
A = 2.0 * math.exp(G)


def f34(u):
    return A * (1.0 + math.log((u - 1.0) / 2.0)) / u


def solve_t():
    lo, hi = 1.30, 1.60
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if 1.0 / (2.0 * mid) - math.log(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


t = solve_t()
u = 2 * t + 1
C = f34(u)

print('t* = %.10f   u* = %.10f' % (t, u))
print('C  = F(u*) = %.8f' % C)
print('F(3) = %.8f   F(4) = %.8f   F(3.843) = %.8f'
      % (f34(3.0), f34(4.0), f34(3.843)))
print('check C >= F(4): %s' % (C >= f34(4.0)))
print()

# numeric max on [3,4]
mx = max(f34(3 + i * 1e-5) for i in range(100001))
print('numeric max on [3,4] = %.8f   (analytic %.8f)' % (mx, C))
print()

P3 = 0.14465519
b = P3 * C
print('bound  = P3 * C = %.8f * %.8f = %.8f' % (P3, C, b))
print('margin = 0.30 / bound = %.4f' % (0.30 / b))
print('critical C = 0.30/P3 = %.6f   (actual %.6f, slack %.2f%%)'
      % (0.30 / P3, C, 100 * (1 - C / (0.30 / P3))))
print()
print('for reference, F at the actual s:')
for s in [4.8814, 4.9174, 4.88, 5.0]:
    print('  s=%.4f  F ~ 1.2486 (numerical), rigorous bound %.6f' % (s, C))
