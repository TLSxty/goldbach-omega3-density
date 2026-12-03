import math
g = 0.5772156649015329
A2 = 2.0 * math.exp(g)          # 2e^gamma = 3.5621448
P3 = 0.4060577282 / (1.0 + math.log(4.0) + 0.4060577282 + 0.0147212)

print('P3 = %.8f   2e^g = %.7f' % (P3, A2))
print()
print('LINEAR SIEVE:  s = log X / log D = 1/theta   (NOT 5*theta)')
print('  constraint: D >= z  <=>  theta >= 1/5 = 0.2')
print('  F(s)=2e^g/s for 1<=s<=3 ; F(3)=2e^g/3 exactly')
print()

def F(s):
    if s <= 3.0:
        return A2 / s
    if abs(s - 4.0) < 1e-12:
        return A2 * (1 + math.log(1.5)) / 4
    if abs(s - 5.0) < 1e-12:
        return 1.248612
    return 1.2486

print('%8s %8s %10s %12s %10s %10s' % ('theta', 's=1/th', 'F(s)', 'P3*F', 'margin', 'feasible'))
for th in [0.20, 0.25, 1.0/3, 0.40, 0.45, 0.50, 4.0/7, 0.60]:
    s = 1.0 / th
    f = F(s)
    b = P3 * f
    print('%8.4f %8.3f %10.6f %12.6f %10.4f %10s'
          % (th, s, f, b, 0.30 / b, 'yes' if th >= 0.2 - 1e-12 else 'no'))

print()
print('BEST feasible: theta = 1/3 (s=3):')
f3 = A2 / 3.0
print('  F(3) = 2e^g/3 = %.7f' % f3)
print('  bound = P3*F(3) = %.6f' % (P3 * f3))
print('  margin = %.4f' % (0.30 / (P3 * f3)))
print('  critical P3 = 0.30/F(3) = %.6f  (actual %.6f, slack %.1f%%)'
      % (0.30 / f3, P3, 100 * (1 - P3 / (0.30 / f3))))
print()
print('If only theta = 1/5 (=z) is available (s=5):')
print('  F(5) = %.7f   bound = %.6f   margin = %.4f'
      % (1.248612, P3 * 1.248612, 0.30 / (P3 * 1.248612)))
