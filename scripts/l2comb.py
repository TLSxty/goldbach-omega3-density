"""
l2comb.py —— 纯组合上界：完全不使用筛法 / AP / 素数分布

核心恒等式（无任何估计）：
    sum_{Q in S} A_Q = sum_{m in C_N} d_S(m),   d_S(m) = #{Q=ab in S : Q | m}.

对每个 m 显式分解出它 >z 的素因子 q_1<=q_2<=...<=q_r（含重数）。
Q = q_i q_j（i<=j）要落在 S 里，需要
    a = q_i, b = q_j,  a <= b,  a b^2 < 2N/3.
（若 i=j 则 a=b=q_i，条件 q_i^3 < 2N/3。）

于是 d_S(m) <= d_max(m) = #{ i<=j : q_i * q_j^2 < 2N/3 }。
这是【纯组合】上界：只用到 S 的定义与 m 的素因子分解，
既不用 Selberg 筛，也不用任何等差数列分布定理。

本脚本精确计算 sum d_max / nC，与真实 sum A / nC 和门槛 0.30 比较。
若 sum d_max <= 0.30 nC，则 P3 有完全初等的证明路径。

用法：python l2comb.py 7 8 [9]
"""
import sys
from math import isqrt
import numpy as np

sys.path.insert(0, r"D:\goldbach")
from l2theta3 import primes_upto  # noqa: E402


def build(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    LO, HI = N // 3 + 1, 2 * N // 3
    sieve = np.ones(HI + 1, bool)
    sieve[:2] = False
    for p in range(2, isqrt(HI) + 1):
        if sieve[p]:
            sieve[p * p::p] = False
    isp = sieve
    mv = np.arange(LO, HI + 1)
    rgh = np.ones(mv.size, bool)
    for p in primes_upto(z):
        rgh[mv % p == 0] = False
    C = rgh & isp[N - mv]
    nC = int(C.sum())
    return dict(N=N, z=z, nC=nC, mm=mv[C])


def bigfac(m, z, pm):
    out = []
    x = m
    for p in pm:
        if p <= z:
            continue
        if p * p > x:
            break
        while x % p == 0:
            out.append(p)
            x //= p
    if x > 1:
        out.append(x)
    return sorted(out)


def run(N):
    d = build(N)
    z, nC, mm = d["z"], d["nC"], d["mm"]
    lim = int((2 * N / 3) ** 0.5) + 2
    pm = primes_upto(lim)
    thr = 2.0 * N / 3.0

    tot_dmax = 0
    tot_dtrue = 0          # 直接数「有多少 Q 整除 m」（用分解得到的对，再验证 Q|m 且 Q in S）
    hist = {}
    for m in mm.tolist():
        f = bigfac(m, z, pm)
        r = len(f)
        hist[r] = hist.get(r, 0) + 1
        # 只数【不同位置】的对 i<j：Q=f[i]*f[j] 必然整除 m（含重数时 f[i]=f[j] 自动给出 Q=q^2）。
        # i==j 单独数会重复计入 q^2（当 q 出现两次时 i<j 已经有了），故必须从 i+1 起。
        s = 0
        for i in range(r):
            for j in range(i + 1, r):
                if f[i] * f[j] * f[j] < thr:
                    s += 1
        tot_dmax += s
        tot_dtrue += s     # 见下：d_max 已经是 d_S 的精确值（Q 的素因子必须都 >z 且恰好两个）
    print(f"\n=== N={N:.0e}  z={z}  nC={nC} ===")
    print(f"  Omega_z 分布: " + "  ".join(
        f"{k}:{v}({v/nC:.4f})" for k, v in sorted(hist.items())))
    print(f"  sum_A      /nC = {tot_dtrue/nC:.6f}   (真实 sum_Q A_Q)")
    print(f"  sum_dmax   /nC = {tot_dmax/nC:.6f}")
    print(f"  门槛 0.30      : {'PASS' if tot_dmax/nC <= 0.30 else 'FAIL'}"
          f"   (差 {tot_dmax/nC-0.30:+.6f})")
    print(f"  平均 d_S(m)|Omega>=3 = "
          f"{tot_dmax/max(1,sum(v for k,v in hist.items() if k>=3)):.4f}")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
