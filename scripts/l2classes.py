# -*- coding: utf-8 -*-
r"""
l2classes.py —— 【决定性】用「全剩余类」的 BDH 型定理时，要付多少倍的损失？

【为什么这个数要紧】
所有现成的 BDH（Barban-Davenport-Halberstam）型定理——包括
Baier, "Bombieri-Vinogradov Type Theorem for Sparse Sets of Moduli" (arXiv:math/0602116) Theorem 1、

    sum_{q in S(Q)} sum_{a=1..q, (a,q)=1} |psi(x;q,a) - x/phi(q)|^2  <<  |S(Q)| * x^2 / (Q * (log x)^A)

——都是对【全部剩余类 a】求和。而我们只需要【一个】剩余类（m ≡ 0 mod Q，等价 p ≡ N mod Q）。
全类界对一个类当然也成立（方向安全），但会松掉一个因子：

    V_Q := sum_{a=1..Q} (A_{Q,a} - |C_N|/Q)^2   >=   D_Q^2 = (A_Q - |C_N|/Q)^2

本脚本直接测量  V_Q / D_Q^2  这个损失因子，并检查

    sum_{Q in S, Q <= N^theta} V_Q   <=   Budget   ?

【定义】
    A_{Q,a} = #{ m in C_N : m ≡ a (mod Q) } ,   a = 0..Q-1
    A_Q     = A_{Q,0}        （因为 Q | m  <=>  m ≡ 0 mod Q）
    E_Q     = |C_N| / Q
    D_Q     = A_Q - E_Q
    V_Q     = sum_a (A_{Q,a} - E_Q)^2
    注意：把模型值统一取 E_Q = |C|/Q，从而 V_Q >= D_Q^2 严格成立。

【用法】
    python l2classes.py 8            # 只跑 Q <= N^0.5 的 252 个（快）
    python l2classes.py 8 0.65       # 跑到 Q <= N^0.65 的全部 4743 个（慢，约 10 分钟）
"""
import sys
import numpy as np


def sieve_bool(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool); rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    Cl = mv[Cm]                      # C_N 的元素本身（用于算 m mod Q）
    nC = int(Cm.sum())

    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    As, Bs = [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        for b in pp[(pp >= a) & (pp <= int((2 * N / (3 * int(a))) ** 0.5))]:
            As.append(int(a)); Bs.append(int(b))
    As = np.array(As, dtype=np.int64); Bs = np.array(Bs, dtype=np.int64)
    Qs = As * Bs
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, Cl=Cl)


def run(N, thmax=0.50):
    d = setup(N)
    nC, Qs, Cl = d["nC"], d["Qs"], d["Cl"]
    lg = np.log10(float(N))
    lim = N ** thmax
    # 只取 Q <= lim，并按 Q 排序（便于分档）
    idx = np.nonzero(Qs <= int(lim))[0]
    idx = idx[np.argsort(Qs[idx])]
    print("N=%d |C|=%d  #S(total)=%d  theta<=%.3f -> #Q=%d  Qmax=%d"
          % (N, nC, len(Qs), thmax, len(idx), int(Qs[idx].max())))

    Allowed = (0.30 * nC - nC * np.sum(1.0 / Qs)) ** 2 / len(Qs)
    sE = nC * float(np.sum(1.0 / Qs))
    print("sumE/|C|=%.6f  Allowed/|C|=%.6f" % (sE / nC, Allowed / nC))

    VD, VQ = 0.0, 0.0
    ratios = []
    D2head = 0.0
    for i in idx:
        Q = int(Qs[i])
        hist = np.bincount(Cl % Q, minlength=Q).astype(float)
        E = nC / float(Q)
        D = hist[0] - E
        VD += D * D
        VQ += float(((hist - E) ** 2).sum())
        if Q != 0:
            ratios.append(((hist - E) ** 2).sum() / max(D * D, 1e-12))
    VQ_total = VQ
    print("\n单类偏差平方和  sum_1class D^2 / |C| = %.6f" % (VD / nC))
    print("全类偏差平方和  sum_allclass V  / |C| = %.6f" % (VQ_total / nC))
    print("损失因子  sum V / sum D^2          = %.4f" % (VQ_total / VD))
    r = np.array(ratios)
    print("逐 Q 的 V_Q/D_Q^2 : 中位 %.3f  均值 %.3f  p90 %.3f  max %.3f"
          % (np.median(r), r.mean(), np.percentile(r, 90), r.max()))

    bud = Allowed
    print("\n判据： sum_allclass V  与  Budget 比")
    print("  Budget/|C| = %.6f" % (bud / nC))
    print("  V/|C|      = %.6f" % (VQ_total / nC))
    print("  判定       = %s (倍数 %.3f)"
          % ("PASS" if VQ_total <= bud else "FAIL", VQ_total / bud))
    print("\n解读：这个倍数就是你用【全剩余类】的 BDH 定理去控【单类】所付的代价。")
    print("      倍数 > 1 说明：即使有一个把全部剩余类都控住的定理，也不够。")


if __name__ == "__main__":
    thm = float(sys.argv[2]) if len(sys.argv) > 2 else 0.50
    run(10 ** int(sys.argv[1] if len(sys.argv) > 1 else 8), thm)
