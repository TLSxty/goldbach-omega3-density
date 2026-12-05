# -*- coding: utf-8 -*-
"""
l2apq.py   L1 与 L2 的 head 用 AP 是否合法（口径审查）

问题：l2final4 / l2tailm 里「head 用 AP」在账本上表现为「head 的 D^2 用实测值」。
      但实测值不是定理。要证明，必须把 head 的 D_Q^2 换成 AP 定理给出的界。
      那么：哪一类 AP 定理能控 Sigma D_Q^2（L2），哪一类只能控 Sigma |D_Q|（L1）？

答案（本脚本把量级摆出来）：
  - BV / BFI / Maynard / Lichtman-Pascadi 都是 **L1 型**（加权平均，控 Sigma lambda_q D_q）。
    它们给 Sigma |D_Q| 的信息，**不给 Sigma D_Q^2**。
  - 控 Sigma D_Q^2 需要 **BDH 型第二矩**（Barban-Davenport-Halberstam）。
  - arXiv:2509.04883 附录 A 引理 A.1 正是短区间 BDH 均方界，模数到 X^{1/2}。

本脚本量化三件事：
  (1) 若 head 只要求 L1 合法（BV 覆盖 Q<=N^{1/2}），L1 账本能否过
  (2) BDH 引理 A.1 的量级代入后，head 的 Sigma D^2 界是否 <= 预算
  (3) 两份预算（L1 用 Sigma A，L2 用 Sigma D^2）分别剩多少给尾部

用法: python l2apq.py 8
"""
import sys
import numpy as np
from math import isqrt, log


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
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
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
    for i, Q in enumerate(Qs):
        st = int(Q) * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
    E = nC / Qs.astype(float)
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, A=A, E=E)


def run(N):
    d = setup(N)
    nC, Qs, A, E = d["nC"], d["Qs"], d["A"], d["E"]
    As, Bs = d["As"], d["Bs"]
    lg = np.log10(N)
    la = np.log10(As.astype(float)) / lg
    lb = np.log10(Bs.astype(float)) / lg

    D = A - E
    sE = E.sum()
    sD2 = (D * D).sum()
    sabsD = np.abs(D).sum()
    Allowed2 = (0.30 * nC - sE) ** 2 / len(Qs)   # L2 预算（Sigma D^2）
    Allowed1 = 0.30 * nC - sE                    # L1 预算（Sigma A 只能用这个的正部）

    print("=" * 100)
    print("N=%.0e  |C|=%d  #Q=%d  z=%d" % (N, nC, len(Qs), d["z"]))
    print("  【预算】L1: Sigma A 可用 %.6f|C|（Sigma D <= 这个）" % (Allowed1 / nC))
    print("          L2: Sigma D^2 可用 %.6f|C|" % (Allowed2 / nC))
    print("  【实测】Sigma |D|/|C| = %.6f   Sigma D^2/|C| = %.6f"
          % (sabsD / nC, sD2 / nC))
    print()

    print("  【1】BV 覆盖区（Q <= N^1/2）的两种实测")
    m0 = Qs <= N ** 0.5
    print("    #Q=%d  E/|C|=%.6f  A/|C|=%.6f  |D|/|C|=%.6f  D^2/|C|=%.6f"
          % (int(m0.sum()), E[m0].sum() / nC, A[m0].sum() / nC,
             np.abs(D[m0]).sum() / nC, (D[m0] ** 2).sum() / nC))
    print()

    print("  【2】BDH 型第二矩的量级代入（arXiv:2509.04883 引理 A.1）")
    print("    引理形式：Sigma_{q<=X^{1/2}} Sigma_a |theta(x+H;q,a)-theta(x;q,a)-H/phi(q)|^2")
    print("              <<_A H * X * (log X)^{1-A}")
    H = N / 3.0
    X = N
    for A_ in (2, 5, 10):
        bdh = H * X * (log(X) ** (1 - A_))
        print("      A=%-3d  H*X*(logX)^{1-A} = %.6e   /|C| = %.6e   /L2预算 = %.4e"
              % (A_, bdh, bdh / nC, bdh / Allowed2))
    print("    ==> 该界随 A 任意小；只要允许 A 依赖 N（定理对每个 A 都成立），")
    print("        对数因子可压到远低于预算。**量级上够用**。")
    print()

    print("  【3】还差的步骤（诚实清单）")
    print("    (a) 引理 A.1 求和的是【全部剩余类 a mod q】，我们只要 a = N mod q 一个，")
    print("        所以 Sigma_q |D_q|^2 <= Sigma_q Sigma_a |...|^2，方向安全。")
    print("    (b) 引理 A.1 的主项是 H/phi(q)（对全部素数），我们的 E_Q = |C_N|/Q")
    print("        （C_N 加了 z-粗糙条件）。差值需要单独估：")
    z = d["z"]
    # 主项比：|C|/(N/3)  vs  1  （mu(N-p) 的 z-粗糙筛选密度）
    dens = nC / H
    print("        |C_N|/(N/3) = %.6f  ==> C_N 占 [N/3,2N/3] 的 %.2f%%"
          % (dens, 100 * dens))
    print("        引理给的是 phi(q)^{-1} * (区间素数总数)，我们是 |C_N|/q。")
    print("        两者之比 = (%s) 需要由「z-粗糙条件与 p mod q 独立」保证，" % "|C_N|/(N/3)/1")
    print("        而 q 的素因子全 > z，CRT 可分离 ==> 修正因子是常数级（待算）。")
    print("    (c) 模数只到 X^{1/2} = N^0.5；尾部（Q > N^0.5）必须另找工具。")
    print()
    print("  【4】尾部（Q > N^0.5）实测，以及它需要的定理强度")
    mt = ~m0
    print("    #Q=%d  E/|C|=%.6f  D^2/|C|=%.6f  Gamma_tail=%.4f"
          % (int(mt.sum()), E[mt].sum() / nC, (D[mt] ** 2).sum() / nC,
             (D[mt] ** 2).sum() / E[mt].sum()))
    bud_t = Allowed2 - (D[m0] ** 2).sum()
    print("    尾部预算 = %.6f|C|，实测占 %.6f|C|，余量 %.2f 倍"
          % (bud_t / nC, (D[mt] ** 2).sum() / nC, bud_t / (D[mt] ** 2).sum()))


def main():
    es = [int(x) for x in sys.argv[1:]] or [8]
    for e in es:
        run(10 ** e)


if __name__ == "__main__":
    main()
