"""
h15verify.py — 最终界的数值核对
  T = T'' - T^(2)
  T'' <= N''_3 * V1 * F(u)        (线性筛上界，或 Selberg 1/(G V1))
  T^(2) >= N^(2)_3 * V1 * f(u)    (线性筛下界)
  => T/|C| <= P3*[<c>*Sfactor - (<c>-1)*f(u)],  u = logD/logz

  A 方案 (线性筛, D=N^{1/2}, u=5/2):  Sfactor = F(2.5) = 2e^g/2.5
  B 方案 (Selberg, D=N^{1/4}, u=5/4): Sfactor = 1/(G(D)*V1)
"""
import numpy as np, math, sys
from math import isqrt
import h8ledger as H

GAMMA = 0.5772156649015329
EG = 2 * math.exp(GAMMA)
P3 = 0.144657013684
CBAR = 1.318712


def linear_F(u):
    if u <= 3:
        return EG / u
    G, h, lag = np.zeros(0), 0, 0
    raise NotImplementedError("u>3 需要递推，本脚本只用到 u<=3")


def linear_f(u):
    if 2 <= u <= 4:
        return EG * math.log(u - 1) / u
    raise NotImplementedError("u>4 需延拓")


def selberg_G(D, z, N):
    """G(D) = Σ_{d|P(z), d<=D, sqfree, (d,N)=1} ∏_{p|d} 1/(p-2)"""
    pr = [int(p) for p in H.primes_upto(z) if N % p != 0]
    facs = [(int(p), 1.0 / (p - 2)) for p in pr]

    # 前向 DP：g[d] = ∏_{p|d} 1/(p-2)；g 必须初始化为 1（乘法单位元）
    g = np.ones(D + 1)
    sf = np.ones(D + 1, dtype=bool)
    # 平方自由掩码必须对全部 p<=z 标记（含 p|N 的 2、5），否则 4/25/49 等会被错算
    for p in [int(q) for q in H.primes_upto(z)]:
        if p * p <= D:
            sf[p * p::p * p] = False
    for p, hp in facs:
        if p > D:
            break
        g[p::p] *= hp
    g[~sf] = 0.0
    g[0] = 0.0
    # 只保留 (d,N)=1 的 d ：把 p|N 的所有倍数清零
    for p in H.primes_upto(z):
        p = int(p)
        if N % p == 0 and p <= D:
            g[p::p] = 0.0
    # 只保留 d | P(z)：把含素因子 p>z 的 d 清零（否则 d=29..53 这类会以权重 1 混入）
    for p in H.primes_upto(D):
        p = int(p)
        if p > z:
            g[p::p] = 0.0
    return float(g.sum())


def cdist(N, z):
    lo, hi = N // 3 + 1, 2 * N // 3
    om = H.omega_z_array(lo, hi, z)
    Iz = H.sieve_rough(lo, hi, z)
    nIz = int(Iz.sum()); N3 = int((Iz & (om == 3)).sum())
    nlo, nhi = N - hi, N - lo
    rgh = H.sieve_rough(nlo, nhi, z)[::-1]
    nC = int((Iz & rgh).sum())
    m3 = np.nonzero(Iz & (om == 3))[0]
    Ws = lo + m3
    # 用最小素因子筛法一次性分解（W 的最大素因子 > z，且 W <= N）
    lim = int(isqrt(int(Ws.max()))) + 1
    spf_pr = [int(p) for p in H.primes_upto(lim)]
    c = np.zeros(Ws.size, dtype=np.int64)
    for i in range(Ws.size):
        x = int(Ws[i]); fac = []
        for p in spf_pr:
            if p * p > x:
                break
            if x % p == 0:
                while x % p == 0:
                    fac.append(p); x //= p
        if x > 1:
            fac.append(x)
        fac.sort()
        cc = 0
        for n in set(fac):
            m = int(Ws[i]) // n
            if m <= n * n:
                cc += 1
        c[i] = cc
    N3pp = int(c.sum())
    N3two = int((c - 1).sum())
    rgh3 = rgh[m3]
    T = int(rgh3.sum())
    Tpp = int(c[rgh3].sum())
    Ttwo = int((c[rgh3] - 1).sum())
    return dict(N=N, z=z, Iz=nIz, N3=N3, C=nC, T=T, Tpp=Tpp, Ttwo=Ttwo,
                Npp=N3pp, Ntwo=N3two, cbar=N3pp / N3)


def run(e):
    N = 10 ** e
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N: z += 1
    while z ** 5 > N: z -= 1
    d = cdist(N, z)
    Iz, N3, C, T = d["Iz"], d["N3"], d["C"], d["T"]
    Tpp, Ttwo, Npp, Ntwo = d["Tpp"], d["Ttwo"], d["Npp"], d["Ntwo"]
    r3 = N3 / Iz
    print(f"\n===== N=10^{e}  z={z} =====")
    print(f"|I_z|={Iz}  N3={N3}  N3/|I_z|={r3:.6f}  (P3 极限 {P3:.6f})")
    print(f"|C|={C}  T={T}  T/|C|={T/C:.6f}")
    print(f"<c> = N''_3/N3 = {d['cbar']:.6f}   (解析 {CBAR:.6f})")
    print(f"T'' = {Tpp}  T''/T = {Tpp/max(T,1):.4f}   T^(2) = {Ttwo}   (T''-T^(2)={Tpp-Ttwo}, 应为 {T})")

    print("  -- A 方案：线性筛, D=N^{1/2}, u=5/2 --")
    u = 2.5
    F, f = linear_F(u), linear_f(u)
    coef = CBAR * F - (CBAR - 1) * f
    print(f"     F(2.5)={F:.6f}  f(2.5)={f:.6f}  系数={coef:.6f}")
    print(f"     界(解析 P3) = {P3*coef:.6f}  余量 {0.30/(P3*coef):.4f}")
    print(f"     界(实测 r3) = {r3*coef:.6f}  余量 {0.30/(r3*coef):.4f}")

    print("  -- B 方案：Selberg 上界(D=N^{1/4}) + 线性筛下界(f(5/2)) --")
    D4 = int(round(N ** 0.25))
    while (D4 + 1) ** 4 <= N: D4 += 1
    while D4 ** 4 > N: D4 -= 1
    G = selberg_G(D4, z, N)
    V1 = math.prod(1 - 1 / (p - 1) for p in H.primes_upto(z) if N % p != 0)
    sfac = 1.0 / (G * V1)
    f2 = linear_f(2.5)              # 下界项仍取 D=N^{1/2}
    coef2 = CBAR * sfac - (CBAR - 1) * f2
    print(f"     D={D4}  G(D)={G:.6f}  V1={V1:.6f}  1/(G V1)={sfac:.6f}  f(2.5)={f2:.6f}")
    print(f"     系数={coef2:.6f}")
    print(f"     界(解析 P3) = {P3*coef2:.6f}  余量 {0.30/(P3*coef2):.4f}")
    print(f"     界(实测 r3) = {r3*coef2:.6f}  余量 {0.30/(r3*coef2):.4f}")

    # 实测规模核对：用实测 r3 与实测 <c>，代入两个界的「实测折算」
    print("  -- 实测规模核对 --")
    print(f"     T''/|C| 实测 = {Tpp/C:.6f}   T^(2)/|C| 实测 = {Ttwo/C:.6f}   T/|C| = {T/C:.6f}")
    print(f"     界/实测T  比值：A={((r3*coef)*C)/T:.4f}   B={((r3*coef2)*C)/T:.4f}")
    return d


if __name__ == "__main__":
    for e in ([int(a) for a in sys.argv[1:]] or [7]):
        run(e)
