# l2honest.py —— 最终诚实账本：所有 Q 都用严格 Selberg 上界 X/G(sqrt(X))
#
# 结论要点：
#   区域 A (X >= z^2): X*Pi 不是上界（是 G(inf) 的倒数，即下界），必须用 X/G(D)。
#   区域 B (X <  z^2): 同样用 X/G(D)，D = floor(sqrt(X))；局部密度公式与 A 相同
#                      （因为 c 的 z-粗糙 <=> p|c 被排除，只要 p <= u <= z）。
# 于是全 Q 的严格上界 = Sigma_Q X_Q / G_Q(floor(sqrt(X_Q)))。
#
# 用法: python l2honest.py 8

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

def fact_simple(q):
    f = []; d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0: q //= d
        d += 1
    if q > 1: f.append(q)
    return f

def local_rho(N, z, Qf, p, u):
    """返回该 p 的剩余类个数 rho；返回 -1 表示全部排除"""
    if p in Qf:
        return -1 if N % p == 0 else 1
    if p <= u:
        return 1 if N % p == 0 else 2
    return 0

def G_and_S(N, z, Qf, D, u, plist):
    gl = []; bad = False
    for p in plist:
        p = int(p)
        if p > u or p > D: break
        r = local_rho(N, z, Qf, p, u)
        if r < 0: bad = True; break
        q = gl  # noqa
        gl.append(r / (p - r))
    if bad: return 0.0, 0.0
    tot = 0.0
    stack = [(0, 1, 1.0)]
    while stack:
        i, prod, w = stack.pop()
        tot += w
        for j in range(i, len(plist)):
            pj = int(plist[j])
            if pj > D: break
            nxt = prod * pj
            if nxt > D: break
            stack.append((j + 1, nxt, w * gl[j]))
    return tot, 0.0

def run(N):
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
    Qs = As * Bs
    nQ = len(Qs)

    plist = primes_upto(int((2.0 * N / 3.0) ** 0.5) + 2)
    A = np.zeros(nQ, dtype=np.int64); Xs = np.zeros(nQ, dtype=np.int64)
    UB = np.zeros(nQ); PI = np.zeros(nQ)
    for i in range(nQ):
        Q = int(Qs[i])
        c1 = (LO + Q - 1) // Q; c2 = HI // Q
        if c2 < c1: continue
        X = c2 - c1 + 1; Xs[i] = X
        A[i] = int(Cm[c1 * Q - LO::Q].sum())
        D = int(X ** 0.5)
        if D < 2: D = 2
        u = D
        Qf = set(fact_simple(Q))
        G, _ = G_and_S(N, z, Qf, D, u, plist)
        UB[i] = X / G if G > 0 else 0.0
        prod = 1.0
        for p in plist:
            p = int(p)
            if p > u: break
            r = local_rho(N, z, Qf, p, u)
            if r < 0: prod = 0.0; break
            prod *= (1.0 - r / p)
        PI[i] = X * prod

    E = nC / Qs.astype(float)
    print("=" * 108)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f"
          % (N, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N)))
    print("  ΣA/|C|=%.6f   ΣE/|C|=%.6f   Σ X·Π/|C|=%.6f   Σ X/G/|C|=%.6f"
          % (A.sum() / nC, E.sum() / nC, PI.sum() / nC, UB.sum() / nC))
    m = Xs >= z * z
    print("  区域A(X>=z^2): #%d  ΣA=%.6f ΣXΠ=%.6f ΣX/G=%.6f  违反(X/G<A)=%d"
          % (int(m.sum()), A[m].sum() / nC, PI[m].sum() / nC, UB[m].sum() / nC,
             int((UB[m] < A[m]).sum())))
    print("  区域B(X< z^2): #%d  ΣA=%.6f ΣXΠ=%.6f ΣX/G=%.6f  违反(X/G<A)=%d"
          % (int((~m).sum()), A[~m].sum() / nC, PI[~m].sum() / nC, UB[~m].sum() / nC,
             int((UB[~m] < A[~m]).sum())))
    print("  ★ 全体违反(X/G<A) = %d   （必须为 0，否则 G 算错）" % int((UB < A).sum()))
    print()
    print("  【L1 严格账本：头部用 AP 主项 E，尾部用严格上界 X/G】")
    print("  %-8s %-7s %-13s %-14s %-9s %s" % ("θ", "#flex", "ΣE_flex/|C|", "ΣX/G_尾/|C|", "合计", "判定"))
    for th in [0.50, 0.525, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70, 1.0]:
        fl = (Qs.astype(float) <= N_ ** 0.5) if False else None
        N_ = N
        flex = (Qs.astype(float) <= N_ ** 0.5) | \
               ((Bs.astype(float) <= N_ ** (th / 2.0)) & (Qs.astype(float) <= N_ ** th))
        tail = ~flex
        he = float(E[flex].sum()) / nC
        tb = float(UB[tail].sum()) / nC
        print("  %-8.4f %-7d %-13.6f %-14.6f %-9.6f %s"
              % (th, int(flex.sum()), he, tb, he + tb, "PASS" if he + tb <= 0.30 else "FAIL"))
    print()
    print("  注：θ=1.0000 等价于全部 Q 都用 AP（不可证，仅作参照）：%.6f" % (E.sum() / nC))

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
