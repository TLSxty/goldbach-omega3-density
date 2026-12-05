# -*- coding: utf-8 -*-
"""
l2wide.py   well-factorable 的「宽版」口径：flex = {Q <= N^theta}

为什么宽版是对的（本轮的关键论证）：

  BFI / Maynard 2020 Thm A 的形式是
      sum_q lambda_q ( sum_{n} a_n (1_{q|n} - 1/phi(q)) )  <<  N (log N)^{-A}
  其中 lambda = alpha * beta，supp(alpha) ⊆ [1, D1]，supp(beta) ⊆ [1, D2]，
  且 **只要求 D1 * D2 <= N^{4/7}**（不要求 D1、D2 各自小）。

  对我们的 q = ab（a <= b，a、b 都是素数），取
      d1 = a, d2 = b  =>  需要 a <= D1 且 b <= D2
  取 D1 = a（恰好覆盖），D2 = N^{4/7}/a，则 b <= D2  <=>  ab <= N^{4/7} <=> q <= N^{4/7}。
  所以 **q <= N^{4/7} 的每个 q=ab 都写成 well-factorable 权**，没有任何额外约束。

  之前 l2l2c.py 用的 flex = {Q <= N^{1/2}} ∪ {b <= N^{theta/2}} 是【严版】，
  等价于 D1 = D2 = N^{theta/2}，比真实的 BFI 弱。本脚本改用宽版重算。

输出：
  (a) L1 账本：head 用 E、tail 用可证上界 U（同 l2honest 的口径）
  (b) L2 账本：head 用 AP（D_Q^2 ~ 0）、tail 用 (lambda-1)^2 * sum E^2
  (c) 两者都给出 theta* 与在 theta = 4/7、3/5、5/8 处的判定

用法: python l2wide.py 8
"""
import sys
import numpy as np
from math import isqrt


def sieve_bool(n):
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    n = int(n)
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


def fact_simple(q, plist):
    f = []
    for p in plist:
        p = int(p)
        if p * p > q:
            break
        if q % p == 0:
            f.append(p)
            while q % p == 0:
                q //= p
    if q > 1:
        f.append(int(q))
    return f


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool)
    rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Qs = []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            Qs.append(a * int(b))
    Qs = np.array(sorted(Qs), dtype=np.int64)
    A = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        st = Q * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
    E = nC / Qs.astype(float)
    return dict(N=N, z=z, nC=nC, Qs=Qs, A=A, E=E, LO=LO, HI=HI, pp=pp, isp=isp,
                spi=np.cumsum(isp))


def U_of(d, i):
    """单点无条件上界 U_Q（同 l2honest / l2final4 口径）"""
    Q = int(d["Qs"][i])
    N, z, LO, HI = d["N"], d["z"], d["LO"], d["HI"]
    c1 = -(-LO // Q)
    c2 = HI // Q
    X = c2 - c1 + 1
    if X <= 0:
        return 0.0
    if X < z * z:
        # c z-粗糙 <=> c = 1 或 c 是素数
        spi = d["spi"]
        cnt = int(spi[c2]) if c2 <= HI else 0
        if c1 >= 2:
            cnt -= int(spi[c1 - 1])
        return float(cnt + (1 if c1 <= 1 <= c2 else 0))
    # Selberg: X / G(D), D = floor(sqrt X)
    Qf = fact_simple(Q, d["pp"])
    D = max(2, isqrt(X))
    u = D
    prod = 1.0
    # 枚举 d<=D 平方自由，累加 g(d)
    # 用小 DP：按素数逐一扩展
    G = [1.0]
    ds = [1]
    for p in d["pp"]:
        p = int(p)
        if p > u or p > D:
            break
        # 局部密度 nu(p)：被排除的剩余类个数
        if p in Qf:
            # p | Q  =>  N - Qc ≡ N (mod p)
            if p > z and d["N"] % p == 0:
                return 0.0          # 整列被排除 => A_Q = 0
            nu = 1 if p <= z else 0
        else:
            if p > z:
                nu = 1              # 排除 c ≡ N/Q (mod p)
            else:
                nu = 1 if d["N"] % p == 0 else 2
        if nu == 0:
            continue
        gp = nu / (p - nu)
        add_d = []
        add_g = []
        for k in range(len(ds)):
            nd = ds[k] * p
            if nd <= D:
                add_d.append(nd)
                add_g.append(G[k] * gp)
        ds.extend(add_d)
        G.extend(add_g)
    Sg = sum(G)
    if Sg <= 0:
        return float(X)
    return float(X / Sg)


def run(N):
    d = setup(N)
    nC, Qs, A, E = d["nC"], d["Qs"], d["A"], d["E"]
    sE = E.sum()
    sE2 = (E * E).sum()
    sA2 = (A * A).sum()
    sAE = (A * E).sum()
    Allowed = (0.30 * nC - sE) ** 2 / len(Qs)
    ratio = A / E

    print("=" * 100)
    print("N=%.0e  |C|=%d  #Q=%d  z=%d  Qmax=%d=N^%.4f"
          % (N, nC, len(Qs), d["z"], Qs.max(), np.log10(Qs.max()) / np.log10(N)))
    print("  sumA/|C|=%.6f  sumE/|C|=%.6f  sumE^2/|C|=%.4f  sumA^2/|C|=%.4f"
          % (A.sum() / nC, sE / nC, sE2 / nC, sA2 / nC))
    print("  Allowed/|C|=%.6f  max A/E=%.4f" % (Allowed / nC, ratio.max()))
    print()

    # 预计算 U 的内存版本：只对大 Q 才算（小 Q 也不贵，但 4743 次可接受）
    print("  预计算 U_Q ...")
    Us = np.array([U_of(d, i) for i in range(len(Qs))])
    print("  sumU/|C|=%.6f   U/A 均值=%.4f   U<A 的个数=%d"
          % (Us.sum() / nC, (Us / np.maximum(A, 1)).mean(), int((Us < A).sum())))
    print()

    thetas = [0.30, 0.35, 0.40, 0.4286, 0.45, 0.50, 0.55, 4 / 7, 0.60, 5 / 8, 0.65, 0.70]
    print("  【A】宽版 flex（Q <= N^theta）+ 可证尾界 U  =>  L1 账本")
    print("   %-8s %6s %6s %12s %12s %12s %12s" %
          ("theta", "#head", "#tail", "E_head/|C|", "U_tail/|C|", "合计/|C|", "判定"))
    print("   " + "-" * 82)
    for th in thetas:
        Q0 = N ** th
        m = Qs <= Q0
        val = E[m].sum() / nC + Us[~m].sum() / nC
        print("   %-8.4f %6d %6d %12.6f %12.6f %12.6f %12s"
              % (th, int(m.sum()), int((~m).sum()), E[m].sum() / nC,
                 Us[~m].sum() / nC, val,
                 "PASS" if val <= 0.30 else "FAIL 超%.1f%%" % (100 * (val / 0.30 - 1))))
    print()

    print("  【B】宽版 flex + 尾部 (lambda-1)^2 * sumE^2  =>  L2 账本")
    print("   %-8s %6s %6s %12s %12s %12s %12s %10s" %
          ("theta", "#head", "#tail", "E_head/|C|", "E2_tail/|C|", "D2_head/|C|",
           "预算/|C|", "lambda需"))
    print("   " + "-" * 96)
    for th in thetas:
        Q0 = N ** th
        m = Qs <= Q0
        sE2t = (E[~m] ** 2).sum()
        sD2h = ((A[m] - E[m]) ** 2).sum()
        budget = Allowed - sD2h
        lam_need = 1.0 + (budget / sE2t) ** 0.5 if sE2t > 0 else 99.0
        ok = "PASS" if (not (~m).any()) or lam_need >= ratio[~m].max() else "FAIL"
        print("   %-8.4f %6d %6d %12.6f %12.6f %12.6f %12.6f %10.4f  %s(实测%.3f)"
              % (th, int(m.sum()), int((~m).sum()), E[m].sum() / nC,
                 sE2t / nC, sD2h / nC, budget / nC, lam_need, ok,
                 ratio[~m].max() if (~m).any() else 0))
    print()
    print("  【C】参考：假设尾部第二矩定理完全成立（用实测 sumD^2）")
    for th in thetas:
        Q0 = N ** th
        m = Qs <= Q0
        val = (((A[~m] - E[~m]) ** 2).sum() + ((A[m] - E[m]) ** 2).sum())
        print("   theta=%-8.4f  sumD^2/|C|=%.6f  Allowed/|C|=%.6f  余量 %.2f 倍"
              % (th, val / nC, Allowed / nC, Allowed / val))


def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    run(10 ** e)


if __name__ == "__main__":
    main()
