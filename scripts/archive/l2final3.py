# l2final3.py —— 把「可证界」的两个区域严格拆开，给出最终判决
#
# 关键结构：设 X_Q = c2-c1+1（c 区间长度），z = N^0.2。
#
# 区域 A（X_Q >= z^2，即 Q <= N/(3z^2) ~ N^0.6/3）：
#     可以用 Selberg 上界筛，筛深 D = floor(sqrt(X_Q)) >= z，
#     界 = X_Q * prod_{p<=D}(1 - rho_p/p) * r(s),  s = log X / log D = 2
#     r(s) 是筛法损失常数（s=2 时线性筛给出 e^gamma=1.781；二维筛更差，取参数）
#
# 区域 B（X_Q < z^2，即 Q > N^0.6/3）：
#     c 无 <=z 的素因子且 c <= X_Q < z^2  ==>  c = 1 或 c 为素数（精确！）
#     界 = 1 + pi(c2) - pi(c1-1)   —— 完全精确，无需筛法
#     但这一界完全用不上「N-Qc 是素数」这个条件，所以很松。
#
# 定理式总界：
#     Sigma_Q A_Q <= Sigma_{flex} E_Q  +  Sigma_{A} BoundA_Q  +  Sigma_{B} BoundB_Q
# 其中 flex 用 AP 主项（需 well-factorable 水平 theta）。
#
# 用法: python l2final3.py 8 [9]

import numpy as np
import sys
from math import log, exp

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

def fact_simple(q):
    f = []
    d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0: q //= d
        d += 1
    if q > 1: f.append(q)
    return f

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
    spi = np.cumsum(isp.astype(np.int64))   # pi(x) = spi[x]
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Cm=Cm, As=As, Bs=Bs, Qs=As * Bs,
                pp=pp, isp=isp, spi=spi)

def pi_cnt(spi, x):
    if x < 2: return 0
    x = int(x)
    if x >= len(spi): x = len(spi) - 1
    return int(spi[x])

def boundA_Q(d, Q, plist, Qf):
    """区域 A: X >= z^2，Selberg 上界（不含损失因子 r）"""
    N_, z, LO, HI = d['N'], d['z'], d['LO'], d['HI']
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0.0, 0
    X = c2 - c1 + 1
    D = int(X ** 0.5)
    if D < z: D = z
    prod = 1.0
    for p in plist:
        p = int(p)
        if p > D: break
        if p in Qf:
            if N_ % p == 0: return 0.0, X     # 全部排除
            rho = 0
        else:
            rho = 1 if (p <= z and N_ % p == 0) else (2 if p <= z else 1)
        if rho >= p: return 0.0, X
        prod *= (1.0 - rho / p)
    return X * prod, X

def boundB_Q(d, Q):
    """区域 B: X < z^2，c 必为 1 或素数（精确）"""
    LO, HI = d['LO'], d['HI']
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0.0, 0
    return float(1 + pi_cnt(d['spi'], c2) - pi_cnt(d['spi'], c1 - 1)), c2 - c1 + 1

def run(N, rs=(1.0, 1.7811, 2.56, 3.33)):
    d = setup(N)
    N_, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    nQ = len(Qs); LO, HI = d['LO'], d['HI']
    print("=" * 112)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f  z^2=%d  N/(3z^2)=%.4g=N^%.4f"
          % (N_, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N_), z * z,
             N_ / (3.0 * z * z), log(N_ / (3.0 * z * z)) / log(N_)))

    A = np.zeros(nQ, dtype=np.int64)
    for i in range(nQ):
        Q = int(Qs[i])
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(d['Cm'][st - LO::Q].sum())
    E = nC / Qs.astype(float)

    plist = primes_upto(int((2.0 * N_ / 3.0) ** 0.5) + 2)
    QC = {}
    for Q in Qs:
        Q = int(Q)
        if Q not in QC: QC[Q] = set(fact_simple(Q))

    BA = np.zeros(nQ); BB = np.zeros(nQ); Xs = np.zeros(nQ, dtype=np.int64)
    for i in range(nQ):
        Q = int(Qs[i])
        X = (HI // Q) - ((LO + Q - 1) // Q) + 1
        Xs[i] = max(0, X)
        if X >= z * z:
            BA[i], _ = boundA_Q(d, Q, plist, QC[Q])
        else:
            BB[i], _ = boundB_Q(d, Q)
    UB = np.where(Xs >= z * z, BA, BB)

    print("  ΣA/|C|=%.6f  ΣE/|C|=%.6f" % (A.sum() / nC, E.sum() / nC))
    print("  区域A: %d 个 Q, ΣBound/|C|=%.6f, 真值ΣA/|C|=%.6f, 松 %.3f 倍"
          % (int((Xs >= z * z).sum()), BA.sum() / nC, A[Xs >= z * z].sum() / nC,
             BA.sum() / max(1e-9, A[Xs >= z * z].sum())))
    m = Xs < z * z
    print("  区域B: %d 个 Q, ΣBound/|C|=%.6f, 真值ΣA/|C|=%.6f, 松 %.3f 倍"
          % (int(m.sum()), BB[m].sum() / nC, A[m].sum() / nC,
             BB[m].sum() / max(1e-9, A[m].sum())))
    print("  合计可证界(无损失)/|C| = %.6f    违反(U<A)=%d"
          % (UB.sum() / nC, int((UB < A).sum())))
    print()

    for r in rs:
        print("  ── 筛损常数 r = %.4f ──" % r)
        print("  %-8s %-7s %-13s %-13s %-13s %-9s %s"
              % ("θ", "#flex", "ΣE_flex/|C|", "Σr·BA_尾/|C|", "ΣBB_尾/|C|", "合计", "判定"))
        best = None
        for th in [0.50, 0.525, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70]:
            flex = (Qs.astype(float) <= N_ ** 0.5) | \
                   ((Bs.astype(float) <= N_ ** (th / 2.0)) & (Qs.astype(float) <= N_ ** th))
            tail = ~flex
            he = float(E[flex].sum()) / nC
            tb = float((BA[tail]).sum()) * r / nC
            tc = float((BB[tail]).sum()) / nC
            tot = he + tb + tc
            print("  %-8.4f %-7d %-13.6f %-13.6f %-13.6f %-9.6f %s"
                  % (th, int(flex.sum()), he, tb, tc, tot,
                     "PASS" if tot <= 0.30 else "FAIL"))
            if tot <= 0.30 and best is None: best = th
        print("     ★ θ* = %s" % ("%.4f" % best if best else "无解(<=0.70)"))
        print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
