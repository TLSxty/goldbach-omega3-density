"""
h12selberg.py — 比较两种上界筛在 level D = N^{1/2} 处的强度。

线性筛：      S <= X * V1 * F(s),  s = log D/log z,  F(s)=2e^g/s (1<=s<=3)
Selberg 筛：  S <= X / G(D),       G(D) = sum_{d|P(z), d<=D, sqfree, (d,N)=1} prod_{p|d} 1/(p-2)

（h(p) = g(p)/(1-g(p))，g(p)=1/(p-1) for p<=z,p∤N；p|N 时 g=h=0）

两者相除即得最终常数比较：
   T_N/|C_N| <= <c>*P3 / (G(D)*V1)      [Selberg]
   T_N/|C_N| <= <c>*P3 * F(s)           [线性]
"""
import numpy as np, math, sys
from math import isqrt
import h8ledger as H

GAMMA = 0.5772156649015329
P3 = 0.144657013684
CBAR = 1.318712
P3PP = CBAR * P3


def gen_h(pr, N, Dmax):
    """返回 [(d, prod_{p|d} 1/(p-2))]，只含平方自由、z-光滑、(d,N)=1、d<=Dmax"""
    out = []
    n = len(pr)

    def rec(i, d, h):
        if i == n:
            out.append((d, h)); return
        rec(i + 1, d, h)
        p = pr[i]
        if N % p != 0 and d * p <= Dmax:
            rec(i + 1, d * p, h / (p - 2))

    rec(0, 1, 1.0)
    out.sort()
    return out


def run(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N: z += 1
    while z ** 5 > N: z -= 1
    pr = [int(p) for p in H.primes_upto(z)]
    V1 = 1.0
    for p in pr:
        if N % p: V1 *= 1.0 - 1.0 / (p - 1)
    D0 = int(N ** 0.5)
    s = math.log(D0) / math.log(z)
    F = 2 * math.exp(GAMMA) / s if s <= 3 else float('nan')

    hh = gen_h(pr, N, 10 ** 7)
    Dv = np.array([d for d, _ in hh])
    Hv = np.array([h for _, h in hh])

    print(f"\n===== N=10^{round(math.log10(N))}  z={z}  V1={V1:.6f}  D0={D0}  s={s:.4f} =====")
    print(f"{'D':>12} {'#d':>6} {'G(D)':>8} {'1/G':>8} {'1/(V1*G)':>10} {'F(s)':>8} {'谁更强':>8}")
    for th in [0.25, 1/3, 0.40, 0.45, 0.50]:
        D = int(N ** th)
        m = Dv <= D
        Gd = float(Hv[m].sum())
        print(f"{D:>12} {int(m.sum()):>6} {Gd:>8.4f} {1/Gd:>8.4f} {1/(V1*Gd):>10.4f} "
              f"{2*math.exp(GAMMA)/(math.log(D)/math.log(z)):>8.4f} "
              f"{'Selberg' if 1/Gd < V1*F else 'linear':>8}")

    # 最终常数
    m = Dv <= D0
    G0 = float(Hv[m].sum())
    c_sel = P3PP / (G0 * V1)
    c_lin = P3PP * F
    print(f"\n[D=N^0.5] G={G0:.6f}  1/G={1/G0:.6f}  V1*F={V1*F:.6f}")
    print(f"  Selberg : T/|C_N| <= {c_sel:.6f}   余量 {0.30/c_sel:.4f}")
    print(f"  linear  : T/|C_N| <= {c_lin:.6f}   余量 {0.30/c_lin:.4f}")
    print(f"  无筛损失(理想): {P3PP:.6f}   余量 {0.30/P3PP:.4f}")


if __name__ == "__main__":
    for e in ([int(a) for a in sys.argv[1:]] or [7]):
        run(10 ** e)
