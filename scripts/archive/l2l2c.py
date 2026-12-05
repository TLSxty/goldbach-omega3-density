# l2l2c.py —— L^2 路线的"诚实"账本：把 AP 覆盖面写对
#
# 之前的 l2l2b.py 假设"所有 Q <= N^θ 都能用 AP"。这只在 θ <= 1/2 时成立（BV，无条件）。
# θ > 1/2 需要 well-factorable 定理，它只覆盖能分解成两部分的模数。
# 对 Q = ab (a<=b 都是 >z 的素数)，自然的分解是 (a,b)，两个因子都要 <= N^{θ/2}
#   =>  b <= N^{θ/2}   （这自动蕴含 Q = ab <= N^θ）
#
# 所以诚实的 flex 集合是：
#   flex(θ) = {Q <= N^(1/2)}                      (BV，无条件，任意模数)
#           ∪ {b <= N^(θ/2)}                       (well-factorable，水平 θ)
#
# L^2 判据：Σ_Q D_Q² <= Allowed，Allowed = (0.30|C| - ΣE)²/(#Q)
#   头部 (flex) 用 AP  => D_Q² 小，保守取 0（或实测值做参照）
#   尾部       用平凡  => D_Q² <= max(E_Q², (λ-1)²E_Q²)，λ 待定
# 于是需要  max(1,(λ-1)²) · Σ_尾 E_Q² <= Allowed - Σ_头 D_Q²(实测)
#
# 输出：对每个 θ，给出 Σ_尾E²、需要的 λ、以及实测的 max(A/E) on 尾部
#
# 用法: python l2l2c.py 8 9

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
    N_, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    nQ = len(Qs); LO, HI = d['LO'], d['HI']
    A = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(d['Cm'][st - LO::Q].sum())
    E = nC / Qs.astype(float)
    D = A - E
    R = A / E
    sE = E.sum(); sE2 = float((E * E).sum()); sD2 = float((D * D).sum())
    Allowed = (0.30 * nC - sE) ** 2 / nQ          # 注意：这是 ΣD² 的预算
    gmax = Allowed / sE

    print("=" * 106)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f"
          % (N_, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N_)))
    print("  ΣE/|C|=%.6f  ΣA/|C|=%.6f  ΣD²/|C|=%.6f  ΣE²/|C|=%.6f"
          % (sE / nC, A.sum() / nC, sD2 / nC, sE2 / nC))
    print("  γ=%.4f  γ*_max=%.2f   ΣD² 预算 = %.4f|C|"
          % (sD2 / sE, gmax, Allowed / nC))
    print()
    print("  【诚实 flex：BV(Q<=N^1/2) ∪ well-factorable(b<=N^(θ/2))】")
    print("  %-7s %-9s %-8s %-13s %-13s %-13s %-11s %-11s %s"
          % ("θ", "#flex", "#尾", "ΣE_flex/|C|", "ΣE²_尾/|C|", "ΣD²_头/|C|", "预算/|C|", "λ需<=", "实测maxA/E(尾)"))
    for th in [0.50, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70]:
        flex = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** (th / 2.0))
        tail = ~flex
        if not tail.any():
            print("  %-7.4f %-9d (尾部为空)" % (th, int(flex.sum()))); continue
        te2 = float((E[tail] ** 2).sum())
        hd2 = float((D[flex] ** 2).sum())
        budget = Allowed - hd2
        if budget <= 0 or te2 <= 0:
            print("  %-7.4f %-9d %-8d %-13.6f %-13.4f %-13.5f %-11.5f %-11s %s"
                  % (th, int(flex.sum()), int(tail.sum()), E[flex].sum() / nC,
                     te2 / nC, hd2 / nC, budget / nC, "—", "预算已用尽"))
            continue
        need = (budget / te2) ** 0.5
        lam = 1 + need if need > 0 else 1.0
        lam = max(lam, 1.0)
        obs = R[tail].max()
        print("  %-7.4f %-9d %-8d %-13.6f %-13.4f %-13.5f %-11.5f %-11.3f %.3f  %s"
              % (th, int(flex.sum()), int(tail.sum()), E[flex].sum() / nC,
                 te2 / nC, hd2 / nC, budget / nC, lam, obs,
                 "OK" if obs <= lam else "NO"))
    print()
    print("  注：λ需 = 1+sqrt(预算/ΣE²_尾)，含义是「尾部每个 Q 都满足 A_Q <= λE_Q」时刚好够。")
    print("      实测maxA/E(尾) 若 <= λ需，则这条路线在数值上可行（但仍需证明）。")
    print()
    print("  【参照：尾部用实测 ΣD²（即假设第二矩定理完全成立）】")
    print("  %-7s %-8s %-13s %-13s %s" % ("θ", "#尾", "ΣD²_尾/|C|", "合计ΣD²/|C|", "vs 预算"))
    for th in [0.50, 0.55, 0.5714, 0.60]:
        flex = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** (th / 2.0))
        tail = ~flex
        td2 = float((D[tail] ** 2).sum())
        print("  %-7.4f %-8d %-13.6f %-13.6f %.2f 倍余量"
              % (th, int(tail.sum()), td2 / nC, sD2 / nC, Allowed / sD2))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
