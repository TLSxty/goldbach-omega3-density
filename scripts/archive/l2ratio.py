# l2ratio.py —— 尾部 A_Q/E_Q 的分布：判断"|D_Q|<=E_Q"这条平凡界有多现实
#
# 需要证明的核心量（P-BR*）：  Σ_Q D_Q² <= γ*_max·Σ_Q E_Q,  D_Q = A_Q-E_Q
#   γ*_max = (0.30|C| - ΣE)²/(#Q·ΣE)
# 若对每个 Q 都有 A_Q <= λ·E_Q，则 D_Q² <= max(E²,(λ-1)²E²)，于是
#   ΣD² <= max(1,(λ-1)²)·ΣE²
# 只要 max(1,(λ-1)²)·ΣE² <= γ*_max·ΣE 即达标。λ 越小越有利。
#
# 本脚本给出：
#   (1) 全部 Q / 各 θ 尾部的 A_Q/E_Q 的最大值、分位数、以及超阈值个数
#   (2) 反解"需要 λ 多小才能达标"
#   (3) λ 与 θ 的关系表
#
# 用法: python l2ratio.py 8

import numpy as np
import sys
from math import log

def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]: s[i * i::i] = False
        i += 1
    return s

def primes_upto(n):
    if n < 2: return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)

def setup(N):
    N = int(N); z = int(round(N ** 0.2))
    LO = N // 3 + 1; HI = 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, dtype=bool); rghv[0] = False
    for p in primes_upto(z): rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    tri = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            tri.append((a, int(b)))
    tri.sort(key=lambda t: t[0] * t[1])
    As = np.array([a for a, b in tri], dtype=np.int64)
    Bs = np.array([b for a, b in tri], dtype=np.int64)
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, mv=mv, Cm=Cm,
                As=As, Bs=Bs, Qs=As * Bs)

def run(N):
    d = setup(N)
    N_, z, nC, Qs, LO, HI = d['N'], d['z'], d['nC'], d['Qs'], d['LO'], d['HI']
    nQ = len(Qs); lN = log(N_)
    E = nC / Qs.astype(float)
    A = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(d['Cm'][st - LO::Q].sum())
    D = A - E
    R = A / E
    sE = E.sum(); sE2 = float((E * E).sum()); sD2 = float((D * D).sum())
    gmax = (0.30 * nC - sE) ** 2 / (nQ * sE)

    print("=" * 104)
    print("N=%.0e z=%d |C|=%d #Q=%d" % (N_, z, nC, nQ))
    print("  ΣE/|C|=%.6f  ΣE²/|C|=%.6f  比值 ΣE²/ΣE=%.2f"
          % (sE / nC, sE2 / nC, sE2 / sE))
    print("  γ=ΣD²/ΣE=%.4f   需要 γ <= γ*_max=%.2f   ⟹ 允许 ΣD² <= %.3f|C|"
          % (sD2 / sE, gmax, gmax * sE / nC))
    print("  若用 ΣD² <= max(1,(λ-1)²)ΣE²，需 max(1,(λ-1)²) <= %.4f"
          % (gmax * sE / sE2))
    lam_need = 1 + (gmax * sE / sE2) ** 0.5
    print("  ⟹ 需要「对一切 Q>N^θ 有 A_Q <= λ·E_Q」，λ <= %.3f" % lam_need)
    print()

    print("  【A_Q/E_Q 的分布（只统计 E_Q>=1 的 Q，即 A 非平凡者）】")
    m0 = E >= 1.0
    print("  全部 Q：%d 个（E>=1 的 %d 个）" % (nQ, int(m0.sum())))
    qs = [50, 90, 99, 100]
    print("  分位数 " + " ".join("%d%%" % q for q in qs))
    print("  " + " ".join("%.2f" % np.percentile(R[m0], q) for q in qs))
    print("  max=%.2f  mean=%.3f" % (R[m0].max(), R[m0].mean()))
    print()

    print("  【按 θ 看尾部：A/E 的最大值、超 1.5/2/3 的个数、以及需要的 λ】")
    print("  %-8s %-8s %-9s %-9s %-9s %-9s %-9s %-10s %s"
          % ("θ", "#尾", "maxA/E", ">1.5", ">2", ">3", "ΣE²/|C|", "允许/|C|", "判定"))
    allow = gmax * sE / nC
    for th in [0.50, 0.525, 0.55, 0.5714, 0.60, 0.625]:
        m = Qs > N_ ** th
        if not m.any(): continue
        te = float((E[m] ** 2).sum()) / nC
        rr = R[m]
        lam = 1 + max(0.0, (allow / te) ** 0.5)
        # 需要的 λ：max(1,(λ-1)²)·ΣE² <= allow
        lam2 = 1 + (allow / te) ** 0.5
        print("  %-8.4f %-8d %-9.2f %-9d %-9d %-9d %-15.4f %-10.4f λ需<=%.2f"
              % (th, int(m.sum()), rr.max(), int((rr > 1.5).sum()),
                 int((rr > 2).sum()), int((rr > 3).sum()), te, allow, lam2))
    print()

    print("  【若把「A_Q<=λE_Q」只用在大 Q，小 Q 用 AP：查找最小可用 θ】")
    print("  %-8s %-12s %-14s %-12s %s" % ("θ", "尾部ΣE²/|C|", "λ_need(尾)", "头ΣD²/|C|", "合计<=允许?"))
    for th in [0.50, 0.525, 0.55, 0.5714, 0.60]:
        m = Qs > N_ ** th
        te = float((E[m] ** 2).sum()) / nC
        hd = float((D[~m] ** 2).sum()) / nC
        lam = 1 + max(0.0, ((allow - hd) / te) ** 0.5) if te > 0 else float('inf')
        ok = hd + te * max(1, (lam - 1) ** 2) <= allow if te > 0 else hd <= allow
        print("  %-8.4f %-12.4f %-14.2f %-12.4f %s"
              % (th, te, lam, hd, "OK" if ok else "NO"))
    print()
    print("  注：λ_need 是「尾部每个 Q 都满足 A_Q<=λE_Q」时刚好够的 λ。")
    print("      实测 max(A_Q/E_Q) 若小于 λ_need，则这条路线在数值上可行。")
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
