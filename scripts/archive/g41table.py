"""统一层级 theta 的完整表：界 = (N3/|I_z|) * F(5*theta)，分母用引理 C 的等式 |C|=|I_z|V1。
同时给出临界 theta*（使界 = 0.30 的最小 theta）。
"""
import math

EG = 0.5772156649015329
A2c = 2.0 * math.exp(EG)
P3 = 0.405956 / 2.807073


def F(s):
    return A2c / s          # 仅在 1<=s<=3 有效


obs = [(7, 60510 / 545289), (8, 618183 / 4957370), ("inf", P3)]
samples = [0.3435, 0.375, 0.40, 4.0 / 9.0, 0.45, 0.475, 0.50]

print("P3 = %.8f" % P3)
print("临界 s* (界=0.30): s* = 2e^gamma*P3/0.30 = %.6f,  theta* = s*/5 = %.6f"
      % (A2c * P3 / 0.30, A2c * P3 / 0.30 / 5.0))
print()

hdr = "%-8s %-8s %-10s" % ("theta", "s=5th", "F(s)")
for tag, _ in obs:
    hdr += " %-26s" % ("N=1e%s" % tag if tag != "inf" else "asymptotic")
print(hdr)

for th in samples:
    s = 5.0 * th
    row = "%-8.4f %-8.4f %-10.6f" % (th, s, F(s))
    for tag, r in obs:
        b = r * F(s)
        row += "  %8.6f (m=%5.3f)     " % (b, 0.30 / b)
    print(row)

print()
print("注: s>3 时 F 不再等于 2e^gamma/s，须用递推值；")
print("    但本题 theta>=0.3435 对应 s<=2.91<3，全部落在解析区。")
