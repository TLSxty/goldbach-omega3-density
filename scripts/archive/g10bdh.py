# -*- coding: utf-8 -*-
"""
g10bdh.py (v2) -- w = 1_{Om_z=3} * 1_{I_z} 的 level of distribution 数值探测

正确期望（关键修正）:
  对 p<=z:  m 是 z-粗糙 => p nmid m; 而 m = N (mod p) 只占 1 个类,
            可容纳 p-1 个类之一  =>  密度 g(p) = 1/(p-1)
  对 p> z:  z-粗糙性对 p 无约束              =>  密度 g(p) = 1/p
  p<=z 且 p|N:  m = N = 0 (mod p) 与 p nmid m 矛盾 =>  g(p)=0, 该 d 直接剔除
  E(d) = T * prod_{p|d} g(p)      <-- 不是 T/phi(d)

待测命题:  Sum_{d<=D} |R(d) - E(d)| = o(T)  在 D = N^theta 处成立到多大 theta。

用法: python g10bdh.py [e] [--max D] [--step]
"""
import sys
import numpy as np
from math import log, isqrt


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, isqrt(int(n)) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def omz_array(lo, hi, z):
    """[lo,hi] 上每个 m 的 Omega_z(m)（>z 素因子按重数计）"""
    n = hi - lo + 1
    x = np.arange(lo, hi + 1, dtype=np.int64)
    cnt = np.zeros(n, dtype=np.int8)
    for p in primes_upto(z):
        p = int(p)
        msk = (x % p == 0)
        while msk.any():
            x[msk] //= p
            cnt[msk] += 1
            msk = (x % p == 0)
    lim = isqrt(hi)
    for p in primes_upto(lim):
        p = int(p)
        if p <= z:
            continue
        msk = (x % p == 0)
        while msk.any():
            x[msk] //= p
            cnt[msk] += 1
            msk = (x % p == 0)
    cnt[x > 1] += 1
    return cnt


def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    N = 10 ** e
    z = int(N ** 0.2)
    lo, hi = N // 3 + 1, 2 * N // 3
    Dmax = isqrt(hi)
    if "--max" in sys.argv:
        Dmax = min(Dmax, int(sys.argv[sys.argv.index("--max") + 1]))
    print(f"N=1e{e}  z={z}  [{lo},{hi}]  Dmax={Dmax}  logN={log(N):.2f}")

    cnt = omz_array(lo, hi, z)
    # z-粗糙掩码
    rough = np.ones(hi - lo + 1, bool)
    for p in primes_upto(z):
        p = int(p)
        rough[((-lo) % p)::p] = False
    ind3 = (cnt == 3) & rough
    T = int(ind3.sum())
    nIz = int(rough.sum())
    print(f"  |I_z|={nIz}  T={T}  T/|I_z|={T/nIz:.6f}")

    # 真值分子 A（N-m 素数）；isp 必须与 ind3 同下标：isp[i] <-> m = lo+i
    # 即 isp 表示的是 N-m = (N-lo) - i 的素性
    top = N - lo                      # i=0 时 N-m 的值
    isp = np.ones(hi - lo + 1, bool)
    for p in primes_upto(isqrt(top)):
        p = int(p)
        # top - i ≡ 0 (mod p)  <=>  i ≡ top (mod p)
        isp[(top % p)::p] = False
    # 素数自身不能被筛掉：i = top - p
    pr = primes_upto(top)
    pr = pr[(pr >= N - hi)]
    isp[top - pr] = True
    A = int((ind3 & isp).sum())
    B = int(isp.sum())
    print(f"  |C_N|={B}  A={A}  A/B={A/B:.6f}  门槛0.30余量={0.30/(A/B):.3f}x")

    # ---- 平方自由、剔除 p<=z 且 p|N 的 d ----
    sf = np.ones(Dmax + 1, bool)
    sf[0] = False
    bad = np.zeros(Dmax + 1, bool)
    for p in primes_upto(Dmax):
        p = int(p)
        if p * p <= Dmax:
            sf[p * p::p * p] = False
        if p <= z and N % p == 0:
            bad[p::p] = True
    good = sf & ~bad

    # g(d) 用筛法累乘（必须从 1 起乘，不能从 0）
    gd = np.ones(Dmax + 1)
    gd[1] = 1.0
    for p in primes_upto(Dmax):
        p = int(p)
        if p <= z and N % p == 0:
            continue
        gp = 1.0 / (p - 1) if p <= z else 1.0 / p
        # gd[p*d] = gd[d]*gp  (d 与 p 互素时)
        gd[p::p] *= gp
    gd[~good] = 0.0
    gd[0] = 0.0
    gd[1] = 1.0

    idx = (np.nonzero(ind3)[0] + lo).astype(np.int64)
    print(f"  枚举 {len(idx)} 个 m 求 AP 和 ...")
    dev = np.zeros(Dmax + 1)
    Rarr = np.zeros(Dmax + 1, dtype=np.int64)
    dlist = np.nonzero(good)[0]
    for d in dlist:
        if d == 1:
            Rarr[1] = len(idx)
            continue
        r = N % d
        Rarr[d] = int(np.count_nonzero((idx % d) == r))
        dev[d] = abs(Rarr[d] - T * gd[d])
    cum = np.cumsum(dev)
    cumE = np.cumsum(T * gd)

    print(f"\n  全范围 Sum_d|R-E| = {cum[-1]:.1f}  (T={T}, 比={cum[-1]/T:.5f})")
    print(f"  全范围 Sum_d E     = {cumE[-1]:.1f}  (比={cumE[-1]/T:.5f})")

    print(f"\n  {'D':>9s} {'#d':>6s} {'Sum|R-E|':>11s} {'/T':>9s} {'SumE/T':>8s} {'theta':>7s}")
    ladder = [10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 300000, 1000000, 3000000]
    for D in ladder:
        if D > Dmax:
            continue
        nd = int(good[:D + 1].sum())
        print(f"  {D:9d} {nd:6d} {cum[D]:11.1f} {cum[D]/T:9.5f} "
              f"{cumE[D]/T:8.4f} {log(D)/log(N):7.4f}")

    print()
    for eps in (1e-1, 5e-2, 2e-2, 1e-2, 5e-3, 1e-3):
        ok = np.nonzero(cum[1:] / T <= eps)[0]
        Dok = int(ok[-1] + 1) if len(ok) else 0
        print(f"  Sum|R-E|/T <= {eps:<7g} 最大 D = {Dok:9d}  "
              f"theta = {log(Dok)/log(N) if Dok > 1 else 0:.4f}")


if __name__ == "__main__":
    main()
