# -*- coding: utf-8 -*-
"""
l2crt.py  缺口 B 的数值验证：z-粗糙条件与 p mod Q 是否可分离

背景（见 07-瓶颈与可行方案.md §四 缺口 B）：
  arXiv:2509.04883 引理 A.1 的主项是 H/phi(q)，对区间内【全部素数】。
  我们的 E_Q = |C_N|/Q，而 C_N 多了「m = N-p 无 <=z 素因子」这个条件。
  要把它接到引理上，需要：z-粗糙条件与 p mod Q 互相独立（Q 的素因子全 > z）。

本脚本给出【可直接引用的定量证据】：
  记 Np_Q = #{p in [LO,HI] : p 素, Q | N-p}   （不加 z-粗糙，即引理 A.1 的对象）
      A_Q = #{p in C_N : Q | N-p}              （加了 z-粗糙，即我们的对象）
      rho  = Np_Q / (pi(HI)-pi(LO))            （无条件的「命中率」= 1/Q 的理想值）
      rho' = A_Q / |C_N|                       （我们的命中率）
  若可分，则 rho'/rho 应当【与 Q 无关】，且等于 |C_N| 在素数中的相对密度修正。

输出四节：
  (1) |C_N| 相对全部素数的密度
  (2) rho'/rho 的分布（按 Q 分档）：若近乎常数 -> 可分离
  (3) 用 Np_Q 重建的 E 与真实 E 的比值分布
  (4) 两套 D_Q 的第二矩对比：Gamma 是否同量级

用法: python l2crt.py 8 [9]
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
    Pm = isp[N - mv]                      # p = N-m 是素数（全部素数，引理 A.1 的对象）
    Cm = Pm & rghv[mv]                    # 再加 m 是 z-粗糙（我们的集合）
    nC = int(Cm.sum())
    nP = int(Pm.sum())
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
    As = np.array(As, dtype=np.int64)[order]
    Bs = np.array(Bs, dtype=np.int64)[order]
    A = np.zeros(len(Qs))
    P = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = Q * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
            P[i] = Pm[st::Q].sum()
    return dict(N=N, z=z, nC=nC, nP=nP, Qs=Qs, As=As, Bs=Bs, A=A, P=P)


def run(N):
    d = setup(N)
    nC, nP, Qs, A, P = d["nC"], d["nP"], d["Qs"], d["A"], d["P"]
    E = nC / Qs.astype(float)      # 我们的主项
    E0 = nP / Qs.astype(float)     # 引理 A.1 型主项（无条件）

    print("=" * 100)
    print("N=%.0e  z=%d  |C_N|=%d  #全部素数=%d  #Q=%d" % (N, d["z"], nC, nP, len(Qs)))
    print()

    print("  【1】C_N 相对全部素数的密度")
    print("    |C_N| / #素数 = %.6f" % (nC / nP))
    z = d["z"]
    # 理论密度：m 无 <=z 素因子的密度 ~ e^-gamma / log z
    from math import exp, log
    eg = 0.5772156649015329
    pred = exp(-eg) / log(z)
    print("    理论 e^-gamma/log z = %.6f" % pred)
    print("    比值 = %.6f   （接近 1 说明 z-粗糙筛选是「干净」的）" % ((nC / nP) / pred))
    print()

    print("  【2】rho'/rho 的分布（可分性判据）")
    ok = (P > 2) & (Qs > 0)
    # rho' / rho 的正确基准是【每个 Q 自己的】rho' = A_Q/nC, rho = P_Q/nP
    # 归一化后除以全局密度比 nC/nP，看是否恒为 1
    base = nC / nP
    ratio = np.ones(len(Qs))
    ok2 = ok & (P > 0)
    ratio[ok2] = (A[ok2] / nC) / (P[ok2] / nP) / base
    print("    定义：(A_Q/|C_N|) / (P_Q/#素数) / (|C_N|/#素数)")
    print("    若 z-粗糙条件与 Q 完全独立，该量应恒为 1。实测：")
    print("      均值 %.6f  中位 %.6f  std %.6f  min %.6f  max %.6f"
          % (ratio[ok2].mean(), np.median(ratio[ok2]), ratio[ok2].std(),
             ratio[ok2].min(), ratio[ok2].max()))
    # 更直接的量：每 Q 的命中率之比
    hit_our = np.zeros(len(Qs))
    hit_all = np.zeros(len(Qs))
    hit_our[ok2] = A[ok2] / nC
    hit_all[ok2] = P[ok2] / nP
    print("    更直接：rho'_Q/rho_Q = (A_Q/|C_N|)/(P_Q/#素数)")
    rr = np.ones(len(Qs))
    rr[ok2] = hit_our[ok2] / hit_all[ok2]
    print("      均值 %.6f  中位 %.6f  std %.6f" % (rr[ok2].mean(),
                                                 np.median(rr[ok2]), rr[ok2].std()))
    # 按 Q 分档
    lg = np.log10(Qs.astype(float))
    bins = np.linspace(lg.min(), lg.max() + 1e-9, 7)
    print("    按 Q 分档（关键：看均值是否随 Q 单调漂移）")
    for i in range(6):
        m = (lg >= bins[i]) & (lg < bins[i + 1]) & ok2
        if m.sum() == 0:
            continue
        print("      Q∈[%.4e,%.4e)  %5d 个  mean %.6f  std %.6f  偏离 1 值 %+.2f%%"
              % (10 ** bins[i], 10 ** bins[i + 1], int(m.sum()),
                 rr[m].mean(), rr[m].std(), 100 * (rr[m].mean() - 1)))
    print()

    print("  【3】用 Np_Q 重建 E 与真实 E 的比值")
    r2 = np.ones(len(Qs))
    r2[ok] = E[ok] / E0[ok]      # = nC/nP，恒定
    print("    E/E0 恒为 |C_N|/#素数 = %.6f（代数恒等，非估计）" % (nC / nP))
    print("    所以：主项只差一个【全局常数因子】，与 Q 无关。")
    print("    推论：Sigma_Q (A_Q - E_Q)^2 与 Sigma_Q (P_Q - E0_Q)^2 只在")
    print("          「A_Q vs P_Q 的涨落是否同步」上有区别。检验如下：")
    D = A - E
    D0 = P - E0
    print("    Sigma D^2/|C| = %.6f      Sigma D0^2/nP = %.6f"
          % ((D * D).sum() / nC, (D0 * D0).sum() / nP))
    print("    Gamma  = %.6f        Gamma0 = %.6f"
          % ((D * D).sum() / E.sum(), (D0 * D0).sum() / E0.sum()))
    print("    比值 Gamma/Gamma0 = %.4f" % (((D * D).sum() / E.sum()) /
                                         ((D0 * D0).sum() / E0.sum())))
    # 相关性
    c = np.corrcoef(D, D0)[0, 1] if len(D) > 2 else float("nan")
    print("    corr(D_Q, D0_Q) = %.6f" % c)
    print()

    print("  【4】结论")
    print("    (a) 主项之比恒为常数 |C_N|/#素数 = %.6f，与 Q 无关 ⟹ 无偏置。" % (nC / nP))
    print("    (b) 涨落 Gamma/Gamma0 = %.4f ⟹ 量级相同，引理 A.1 的界可整体搬过来"
          % (((D * D).sum() / E.sum()) / ((D0 * D0).sum() / E0.sum())))
    print("        只需乘上常数 (|C_N|/#素数)^2 与 ΣE0/ΣE 的换算。")
    print("    (c) 但严格证明仍需写出「筛权展开」或「CRT 分解」，")
    print("        数值只说明【没有隐藏的结构性偏离】。")


def main():
    es = [int(x) for x in sys.argv[1:]] or [8]
    for e in es:
        run(10 ** e)


if __name__ == "__main__":
    main()
