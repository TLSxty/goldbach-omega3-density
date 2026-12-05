# -*- coding: utf-8 -*-
"""
l2gapb.py  缺口 B 的精确分解：把 A_Q 拆成「全部素数」减去「被筛掉的」

记号（全部是精确恒等式，无估计）：
  P_Q  = #{p in [LO,HI] : p 素,  Q | N-p}                    ← arXiv:2509.04883 引理 A.1 的对象
  A_Q  = #{p in [LO,HI] : p 素, m=N-p 无 <=z 素因子, Q|N-p}   ← 我们的对象
  R_Q  = P_Q - A_Q                                            ← 被 z-粗糙筛掉的计数
  E0_Q = nP/Q,  E_Q = nC/Q,  c_Q = (nP-nC)/Q

则【精确】：
  A_Q - E_Q = (P_Q - E0_Q) - (R_Q - c_Q)
所以
  Σ(A-E)² ≤ 2Σ(P-E0)² + 2Σ(R-c)²        （(x-y)² ≤ 2x²+2y²）

⟹ 缺口 B 归约为两件事：
   (I)  Σ(P-E0)²  ← 引理 A.1 控的量（需换算主项口径）
   (II) Σ(R-c)²   ← 新对象：R_Q 的第二矩

用法: python l2gapb.py 8 [9]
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


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool)
    rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Pp = isp[N - mv]
    Cp = Pp & rghv[mv]
    nP = int(Pp.sum())
    nC = int(Cp.sum())
    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    As, Bs = [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            As.append(a)
            Bs.append(int(b))
    Qs = np.array([x * y for x, y in zip(As, Bs)], dtype=np.int64)
    order = np.argsort(Qs)
    Qs = Qs[order]
    A = np.zeros(len(Qs))
    P = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = Q * ((LO + Q - 1) // Q) - LO
        if st < len(Cp):
            A[i] = Cp[st::Q].sum()
            P[i] = Pp[st::Q].sum()
    return dict(N=N, z=z, nP=nP, nC=nC, Qs=Qs, A=A, P=P)


def run(N):
    d = setup(N)
    nP, nC, Qs, A, P = d["nP"], d["nC"], d["Qs"], d["A"], d["P"]
    E = nC / Qs.astype(float)
    E0 = nP / Qs.astype(float)
    R = P - A
    c = (nP - nC) / Qs.astype(float)

    D = A - E
    D0 = P - E0
    DR = R - c

    sE = E.sum()
    sD2 = (D * D).sum()
    sD02 = (D0 * D0).sum()
    sDR2 = (DR * DR).sum()

    print("=" * 100)
    print("N=%.0e  z=%d  |C_N|=%d  #素数=%d  #Q=%d"
          % (N, d["z"], nC, nP, len(Qs)))
    print()
    print("  【1】三量（全部除以 |C_N|）")
    print("    ΣE_Q/|C|      = %.6f" % (sE / nC))
    print("    ΣE0_Q/|C|     = %.6f" % (E0.sum() / nC))
    print("    Σ(P-A)_Q/|C|  = %.6f   （被 z-粗糙筛掉的比例）" % (R.sum() / nC))
    print()
    print("  【2】第二矩")
    print("    Σ(A-E)²/|C|   = %.6f   Γ  = %.4f" % (sD2 / nC, sD2 / sE))
    print("    Σ(P-E0)²/|C|  = %.6f   Γ0 = %.4f" % (sD02 / nC, sD02 / E0.sum()))
    print("    Σ(R-c)²/|C|   = %.6f   ΓR = %.4f" % (sDR2 / nC, sDR2 / sE))
    print()
    print("  【3】(x-y)² ≤ 2x²+2y² 给出的界")
    ub = 2 * sD02 + 2 * sDR2
    print("    2ΣD0² + 2ΣDR² = %.6f /|C|" % (ub / nC))
    print("    实际 ΣD²        = %.6f /|C|" % (sD2 / nC))
    print("    界/实际 = %.4f 倍" % (ub / sD2))
    print("    其中 2ΣD0² 占 %.2f%%，2ΣDR² 占 %.2f%%"
          % (100 * 2 * sD02 / ub, 100 * 2 * sDR2 / ub))
    print()
    print("  【4】(II) 的结构")
    print("    ΣR_Q = %d，Σc_Q = %.1f（按 1/Q 权重），比 ΣR/Σc = %d"
          % (int(R.sum()), c.sum(), int(R.sum() / c.sum())))
    print("    注：R_Q 只统计「在 Q 的同一个剩余类里被 z-粗糙筛掉」的那部分，")
    print("        所以 ΣR < nP-nC 是正常的（后者把全部被筛掉的素数都算了）。")
    m = c > 0.5
    rr = np.ones(len(Qs))
    rr[m] = R[m] / c[m]
    lg = np.log10(Qs.astype(float))
    bins = np.linspace(lg.min(), lg.max() + 1e-9, 5)
    print("    按 Q 分档 R_Q/c_Q（应≈1，若无偏置）：")
    for i in range(4):
        mm = (lg >= bins[i]) & (lg < bins[i + 1]) & m
        if mm.sum() == 0:
            continue
        print("      Q∈[%.3e,%.3e)  %5d 个  mean %.4f  std %.4f"
              % (10 ** bins[i], 10 ** bins[i + 1], int(mm.sum()),
                 rr[mm].mean(), rr[mm].std()))
    print()
    print("  【5】判定（L² 预算 = %.6f|C|）"
          % (((0.30 * nC - sE) ** 2 / len(Qs)) / nC))
    gR = sDR2 / sE
    print("    Γ0 = %.3f   ΓR = %.3f   Γ = %.3f" % (sD02 / E0.sum(), gR, sD2 / sE))
    if ub < (0.30 * nC - sE) ** 2 / len(Qs):
        print("    ★ 2ΣD0²+2ΣDR² = %.4f|C| < L² 预算 ⟹ 若两段各自可证，整体直接过关。"
              % (ub / nC))
    else:
        print("    界 %.4f|C| 超预算，需要更紧的组合（用 (x-y)² 的精确展开而非三角不等式）。"
              % (ub / nC))


def main():
    es = [int(x) for x in sys.argv[1:]] or [8]
    for e in es:
        run(10 ** e)


if __name__ == "__main__":
    main()
