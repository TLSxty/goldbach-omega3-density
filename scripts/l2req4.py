# l2req4.py —— 修正 flex 集合：well-factorable 定理的【两个】条件
#
# 【修正 l2req3 的错误】
# l2req3 用 flex = {Q<=N^0.5} ∪ {b <= N^mu}，漏了第二个必要条件。
# 水平 theta 的 well-factorable 均值定理形如
#       sum_{q <= x^theta} lambda_q * (AP 误差)  =  o(...)
# 其中 lambda = alpha * beta, supp(alpha), supp(beta) ⊆ [1, x^{theta/2}]。
# 对我们的 lambda_q = 1{q = ab, z<a<=b, ab^2 < 2N/3}（天然是两次卷积）：
#       条件 1:  b <= N^{theta/2} =: N^mu       （第二个因子在范围内）
#       条件 2:  Q = ab <= N^theta = N^{2mu}    （权支撑在求和范围内）
# l2req3 只用了条件 1，把 b 小而 Q 大的模数也算进 flex，高估了覆盖面。
#
# flex(mu) = { Q <= N^{1/2} }          ← BV，对所有模数成立，无 well-factorable 要求
#          ∪ { b <= N^mu 且 Q <= N^{2mu} }   ← BFI/Maynard，theta = 2mu
#
# 用法: python l2req4.py 8 [9]

import numpy as np
import sys
from math import log, exp, sqrt

EULER = 0.5772156649015329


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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, rghv=rghv, mv=mv, Cm=Cm,
                As=As, Bs=Bs, Qs=As * Bs)


def sqrtfac(Q):
    f = []; q = int(Q); d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0: q //= d
        d += 1
    if q > 1: f.append(q)
    return f


def pi_factor(N, z, Q, u, plist):
    qf = set(sqrtfac(Q))
    val = 1.0
    for p in plist:
        p = int(p)
        if p > u: break
        if p <= z:
            rho = 1 if (p in qf or N % p == 0) else 2
        else:
            rho = 0 if p in qf else 1
        if rho: val *= (1.0 - rho / p)
    return val


def run(N):
    d = setup(N)
    N_, z, nC, Qs, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['Bs']
    plist = [int(p) for p in primes_upto(int(max(Qs) ** 0.5) + 2)]
    lN = log(N_)

    E = nC / Qs.astype(float)
    A = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((d['LO'] + Q - 1) // Q) * Q
        if st > d['HI']: continue
        A[i] = int(d['Cm'][st - d['LO']::Q].sum())
    S0 = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        Q = int(Q)
        c1 = (d['LO'] + Q - 1) // Q; c2 = d['HI'] // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        S0[i] = X * pi_factor(N_, z, Q, int(sqrt(X)), plist)

    isBV = Qs <= N_ ** 0.5
    print("=" * 100)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  ΣA/|C|=%.6f  ΣE/|C|=%.6f"
          % (N_, z, nC, len(Qs), A.sum() / nC, E.sum() / nC))
    print("  Σ X·Π(√X)/|C| = %.6f  (Λ=1)     Qmax=%.0f=N^%.4f"
          % (S0.sum() / nC, Qs[-1], log(int(Qs[-1])) / lN))
    print()

    print("  (a) 只用严格已知：BV ∪ BFI(b<=N^2/7, Q<=N^4/7)，Λ=1")
    f = isBV | ((Bs <= N_ ** (2.0 / 7.0)) & (Qs <= N_ ** (4.0 / 7.0)))
    bnd = (E[f].sum() + S0[~f].sum()) / nC
    print("      #flex=%d  ΣE_flex/|C|=%.6f  尾/|C|=%.6f  bound=%.6f  %s"
          % (int(f.sum()), E[f].sum() / nC, S0[~f].sum() / nC, bnd,
             "PASS" if bnd <= 0.30 else "超 %.1f%%" % (100 * (bnd / 0.30 - 1))))
    print()

    grid = np.linspace(0.0, 0.40, 4001)
    print("  (b) 反解所需 μ（含 Q<=N^{2μ} 约束）")
    print("  %-8s %-9s %-10s %-11s %-13s %-13s" %
          ("Λ", "μ*", "θ*=2μ*", "bound", "θ=4/7 的 bound", "θ=3/5 的 bound"))
    for Lam in [1.00, 1.10, 1.20, 1.30103, 1.50, 1.7811]:
        thr = N_ ** (2 * grid)[:, None] if False else None
        vals = np.zeros(len(grid))
        for k, mu in enumerate(grid):
            th = 2 * mu
            fk = isBV | ((Bs <= N_ ** mu) & (Qs <= N_ ** th))
            vals[k] = (E[fk].sum() + Lam * S0[~fk].sum()) / nC
        idx = np.nonzero(vals <= 0.30)[0]
        if len(idx):
            mstar = grid[idx[0]]; bstar = vals[idx[0]]; s1 = "%.4f" % mstar
            s2 = "%.4f" % (2 * mstar)
        else:
            mstar = float('nan'); bstar = float('nan'); s1 = "无解"; s2 = "-"
        def at(mu):
            fk = isBV | ((Bs <= N_ ** mu) & (Qs <= N_ ** (2 * mu)))
            return (E[fk].sum() + Lam * S0[~fk].sum()) / nC
        b47 = at(2.0 / 7.0); b35 = at(0.30)
        mk = ""
        if not np.isnan(mstar):
            if 2 * mstar <= 4.0 / 7.0 + 1e-9: mk = "  ← BFI 就够"
            elif 2 * mstar <= 0.60: mk = "  ← 需 Maynard 3/5"
            elif 2 * mstar <= 0.625: mk = "  ← 需 Pascadi 5/8"
            else: mk = "  ← 超出 5/8"
        print("  %-8.4f %-9s %-10s %-11s %-13.4f %-13.4f%s"
              % (Lam, s1, s2, ("%.4f" % bstar) if not np.isnan(bstar) else "-",
                 b47, b35, mk))
    print()
    print("  参照: BFI 4/7 (μ=0.2857)   Maynard 3/5 (μ=0.3000)   "
          "Pascadi 5/8 (μ=0.3125)")
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
