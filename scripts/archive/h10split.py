"""
h10split.py — 把 A_d = #{m in I_z : Omega_z(m)=3, d | N-m} 写成两变量卷积，
使 FT Lemma 4.10（Q <= X^{1/2}/(logX)^A）可以直接作用。

设 W = q1 q2 q3 (q1<=q2<=q3, 均 > z)。取 n = "某个素因子"，m = W/n。
则 (m,n) 与 W 的对应有重数 c(W) = #{素因子 n : W/n <= n^2} = #{n : W <= n^3}。
对 W 排序后 c(W) = 1 + [q2^2 >= q1 q3]，取值 1 或 2。

于是 T = #{W} <= T'' := #{ (m,n) : m<=n^2, mn in [N/3,2N/3],
                                  m 的素因子均 >z 且 Omega(m)=2, n>z 素,
                                  P^-(N-mn) > z }
且 T'' = sum_d mu(d) A''_d，A''_d ~ N3''/phi(d)，N3'' = sum_W c(W)。

本脚本数值核对 c(W) 的分布与 N3''，以及 T'' 的规模。
"""
import numpy as np, math, sys
from math import isqrt
import h8ledger as H


def run(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N: z += 1
    while z ** 5 > N: z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    pr = [int(p) for p in H.primes_upto(z)]
    om = H.omega_z_array(lo, hi, z)
    Iz = H.sieve_rough(lo, hi, z)
    nIz = int(Iz.sum()); N3 = int((Iz & (om == 3)).sum())

    nlo, nhi = N - hi, N - lo
    rgh = H.sieve_rough(nlo, nhi, z)[::-1]
    nC = int((Iz & rgh).sum())

    Ws = lo + np.nonzero(Iz & (om == 3))[0]
    # 完全分解每个 W（W 的素因子全部 > z）
    c = np.zeros(Ws.size, dtype=np.int64)
    Tp = 0
    idx_rgh = rgh[np.nonzero(Iz & (om == 3))[0]]      # N-W 是否 z-粗糙
    for i, W in enumerate(Ws):
        x = int(W); fac = []
        for p in pr:                                   # 只需试到 z 之上的素因子
            break
        # 用试除到 sqrt 的方式分解（W 的所有素因子 > z，数量 <= 4）
        x = int(W); fac = []
        d = 2
        # 直接筛法：用 primes_upto(sqrt(W)) —— 对 1e7/1e8 可行但慢，改用下面的预筛
        fac = []
        for p in H.primes_upto(isqrt(int(W)) + 1):
            if x % p == 0:
                while x % p == 0:
                    fac.append(int(p)); x //= p
            if x == 1:
                break
        if x > 1:
            fac.append(int(x))
        fac.sort()
        cc = sum(1 for n in set(fac) if W % n == 0 and W // n <= n * n)
        c[i] = cc
        if idx_rgh[i]:
            Tp += int(cc)

    T = int((Iz & (om == 3) & rgh).sum())
    N3pp = int(c.sum())
    print(f"\n===== N=10^{round(math.log10(N))}  z={z} =====")
    print(f"|I_z|={nIz}  N3={N3}  |C_N|={nC}  T={T}  T/|C_N|={T/nC:.6f}")
    vals, cnts = np.unique(c, return_counts=True)
    print("c(W) 分布：", dict(zip(vals.tolist(), cnts.tolist())))
    print(f"N3'' = sum_W c(W) = {N3pp}   N3''/N3 = {N3pp/N3:.4f}")
    print(f"T'' (含 N-W 粗糙) = {Tp}   T''/T = {Tp/max(T,1):.4f}   T''/|C_N| = {Tp/nC:.6f}")
    print(f"判据：T <= T''，且 T''/|C_N| 需 < 0.30  -> 余量 {0.30*nC/max(Tp,1):.3f}")


if __name__ == "__main__":
    for e in ([int(a) for a in sys.argv[1:]] or [7]):
        run(10 ** e)
