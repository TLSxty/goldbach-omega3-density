"""\u7edf\u4e00 theta = 1/2 \u7684\u7248\u672c\uff08BV/BDH \u7684\u7ecf\u5178\u6781\u9650\u6c34\u5e73\uff09\u3002
\u4e0a\u754c\uff1aNum <= N3 * V1(z) * F(5/2) = N3*V1*2e^gamma/2.5
\u4e0b\u754c\uff08\u7b49\u5f0f\uff09\uff1a|C| = |I_z| * V1(z)
\u4e24\u4e2a\u6bd4\u503c\u90fd\u5e26\u540c\u4e00\u4e2a V1\uff0c\u76f8\u9664\u65f6\u7cbe\u786e\u62b5\u6d88\u3002
"""
import sys
import math
import numpy as np
sys.path.insert(0, r"D:\goldbach")
from g12lin import build, V_prod

EG = 0.5772156649015329
A2c = 2.0 * math.exp(EG)
F_2p5 = A2c / 2.5
P3 = 0.405956 / 2.807073

print("2e^gamma = %.9f" % A2c)
print("F(5/2)   = 2e^gamma/2.5 = %.9f" % F_2p5)
print("P3       = %.8f" % P3)
print("P3*F(5/2)= %.9f   0.30/that = %.6f" % (P3 * F_2p5, 0.30 / (P3 * F_2p5)))
print()

rows = []
for e in [int(x) for x in sys.argv[1:]] or [7]:
    N = 10 ** e
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo, hi, LEN, rough, ind3, isp, pr = build(N, z)
    Iz = int(rough.sum())
    N3 = int(ind3.sum())
    C = int((rough & isp).sum())
    Num = int((rough & ind3 & isp).sum())
    V1 = V_prod(z, z, N)
    up = N3 * V1 * F_2p5
    dn = Iz * V1
    print("N=%-9d z=%-4d |I_z|=%-9d N3=%-7d |C|=%-8d Num=%-6d V1=%.6f"
          % (N, z, Iz, N3, C, Num, V1))
    print("   \u4e0a\u754c N3*V1*F = %10.1f (\u5bf9 Num %.4f\u500d) | \u5206\u6bcd Iz*V1 = %10.1f (\u5bf9 |C| %.4f\u500d)"
          % (up, up / Num, dn, dn / C))
    print("   \u754c = %.6f  (\u771f\u503c %.6f)  \u4f59\u91cf %.4f  %s"
          % (up / dn, Num / C, 0.30 / (up / dn), "PASS" if up / dn < 0.30 else "FAIL"))
    print()
    rows.append((N, Iz, N3, C, Num, V1, up / dn, Num / C))

# \u7528\u5b9e\u6d4b N3/Iz \u4ee3\u66ff P3 \u7684\u7248\u672c\uff08\u9664\u6389\u4f53\u79ef\u6e10\u8fd1\u8fd9\u4e00\u6b65\uff09
print("\u53ea\u7528\u5b9e\u6d4b\u503c\uff08\u4e0d\u4f9d\u8d56\u5f15\u7406 A\uff09\uff1a")
for (N, Iz, N3, C, Num, V1, r, true) in rows:
    b = (N3 / Iz) * F_2p5
    print("  N=%-9d \u754c %.6f  \u4f59\u91cf %.4f  %s"
          % (N, b, 0.30 / b, "PASS" if b < 0.30 else "FAIL"))
