# l2gap.py —— 差距究竟在哪一段模数上？（诊断脚本）
#
# 【问题】
# l2req4 判：严格已知（BV ∪ BFI，Λ=1）给 bound = 0.3494，超门槛 16.5%。
# 反解所需 μ* = 0.3116（θ* = 0.6232），略高于 Pascadi 的 5/8 = 0.6250... 等等，
# 0.6232 < 0.6250，其实 Pascadi 就【刚好够】。真正的短板是：
#   (i)  Λ 必须 = 1（区间型 Selberg 常数无损），而实际 Λ 可能 > 1；
#   (ii) μ* = 0.3116 极其贴近 5/8 = 0.3125，没有任何余量。
#
# 【本脚本要回答】
# 超出的 0.0494|C| 来自哪一段 Q？如果集中在某一段，是否能用局部更强的定理补上？
# 把 [z^2, Qmax] 分成若干段，逐段打印
#   #Q、ΣE、ΣS0（Λ=1 单价）、ΣA 真值、ΣF(√X) 真值、以及"若这一段全部用 AP 能省多少"
#
# 用法: python l2gap.py 8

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


def F_exact(d, Q, u):
    N, LO, HI, z = d['N'], d['LO'], d['HI'], d['z']
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0
    X = c2 - c1 + 1
    ok = np.ones(X, dtype=bool)
    for p in primes_upto(max(z, 2)):
        p = int(p); st = (-c1) % p
        if st < X: ok[st::p] = False
        if Q % p:
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
    for p in primes_upto(int(u)):
        p = int(p)
        if p <= z or Q % p == 0: continue
        r = (N % p) * pow(Q % p, p - 2, p) % p
        st = (r - c1) % p
        if st < X: ok[st::p] = False
    return int(ok.sum())


def run(N):
    d = setup(N)
    N_, z, nC, Qs, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['Bs']
    plist = [int(p) for p in primes_upto(int(max(Qs) ** 0.5) + 2)]
    lN = log(N_)

    E = nC / Qs.astype(float)
    A = np.zeros(len(Qs), dtype=np.int64)
    S0 = np.zeros(len(Qs)); FX = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((d['LO'] + Q - 1) // Q) * Q
        if st <= d['HI']: A[i] = int(d['Cm'][st - d['LO']::Q].sum())
        c1 = (d['LO'] + Q - 1) // Q; c2 = d['HI'] // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        u = int(sqrt(X))
        S0[i] = X * pi_factor(N_, z, Q, u, plist)
        FX[i] = F_exact(d, Q, u)

    print("=" * 104)
    print("N=%.0e z=%d |C|=%d #Q=%d" % (N_, z, nC, len(Qs)))
    print("  ΣA/|C|=%.6f  ΣE/|C|=%.6f  ΣS0/|C|=%.6f  ΣF(√X)/|C|=%.6f"
          % (A.sum() / nC, E.sum() / nC, S0.sum() / nC, FX.sum() / nC))
    print()

    edges = [0.0, 0.45, 0.50, 0.525, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70]
    print("  %-11s %-7s %-11s %-11s %-11s %-11s %-9s" %
          ("Q 区间", "#Q", "ΣE/|C|", "ΣS0/|C|", "ΣF/|C|", "ΣA/|C|", "Λ_need"))
    prev = 0.0
    for k in range(1, len(edges) + 1):
        hi = edges[k] if k < len(edges) else 1.0
        m = (Qs > N_ ** prev) & (Qs <= N_ ** hi)
        if m.sum() == 0:
            prev = hi; continue
        print("  %-11s %-7d %-11.6f %-11.6f %-11.6f %-11.6f %-9s"
              % ("%s..%s" % (("%.3f" % prev) if prev > 0 else "z^2", "%.3f" % hi),
                 int(m.sum()), E[m].sum() / nC, S0[m].sum() / nC,
                 FX[m].sum() / nC, A[m].sum() / nC,
                 ("%.3f" % (FX[m].sum() / S0[m].sum())) if S0[m].sum() > 0 else "-"))
        prev = hi
    print()

    # 若每一段都用最优（min(F, E)）——即假设所有模数都能用 AP
    print("  参照：全 AP        bound = %.6f" % (E.sum() / nC))
    print("        全 F(√X)真值 bound = %.6f" % (FX.sum() / nC))
    print("        全 S0(Λ=1)   bound = %.6f" % (S0.sum() / nC))
    print("        严格已知      bound = 0.349386（超 16.5%%）")
    print()

    # 关键诊断：BV∪BFI 之外的那部分，即使 Λ=1 也超，需要 Λ < 1 或更多 AP
    f = (Qs <= N_ ** 0.5) | ((Bs <= N_ ** (2.0 / 7.0)) & (Qs <= N_ ** (4.0 / 7.0)))
    tail = ~f
    print("  BV∪BFI 之外的尾部：%d 个 Q" % int(tail.sum()))
    print("    ΣE(tail)/|C| = %.6f     ΣS0(tail)/|C| = %.6f     ΣF(tail)/|C| = %.6f"
          % (E[tail].sum() / nC, S0[tail].sum() / nC, FX[tail].sum() / nC))
    print("    预算 = 0.30 - %.6f = %.6f" % (E[f].sum() / nC, 0.30 - E[f].sum() / nC))
    print("    Λ 需要 <= %.4f 才能 PASS（Λ=1 时已超 %.1f%%）"
          % ((0.30 - E[f].sum() / nC) / (S0[tail].sum() / nC),
             100 * ((E[f].sum() + S0[tail].sum()) / nC / 0.30 - 1)))
    print()
    print("  说明：Λ_need = 该段 ΣF(√X)/ΣS0 < 1 表示 S0 估计在该段偏大（有增益空间）")
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
