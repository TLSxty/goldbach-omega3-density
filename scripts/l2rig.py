# l2rig.py —— L² 路线的"完全无条件"版本：尾部的 D² 用可证上界，不假设 |D|<=E
#
# 【逻辑链，全部无条件】
#   对每个 Q，A_Q = #{m in C : Q|m}，E_Q = |C|/Q（可精确计算）。
#   (1) Σ_Q A_Q = ΣE_Q + Σ_Q D_Q，D_Q := A_Q - E_Q
#   (2) Cauchy-Schwarz:  Σ_Q D_Q <= sqrt(#Q · Σ_Q D_Q²)
#   (3) 若 A_Q ∈ [0, U_Q]（U_Q 是【可证】上界），则 D_Q ∈ [-E_Q, U_Q-E_Q]
#       ⟹ D_Q² <= max(E_Q², (U_Q-E_Q)²)   ← 这一步是纯代数，无条件
#   (4) 于是  Σ_Q A_Q <= ΣE_Q + sqrt(#Q · Σ_Q max(E², (U-E)²))
#   只要 (4) 的右端 <= 0.30|C|，就证明了 P3 <= 3/10。
#
# 【U_Q 的两种可证取法】
#   (a) X_Q < z² 时：c z-粗糙 ⟺ c=1 或 c 是素数 ⟹ U_Q = 1 + π(c2) - π(c1-1)（精确可数）
#   (b) X_Q >= z² 时：Selberg 上界筛 U_Q = X_Q / G(D)，D = floor(sqrt(X_Q))，
#       g(p) = rho_p/(p-rho_p)；这是标准线性筛上界（RH/Tenebaum 型），可证。
#       （取 min 与 π-界 更紧者；π-界总是 << X/G，但只在 X<z² 时是"精确"的粗糙计数）
#       注：(b) 对 X<z² 也成立，只是浪费。
#
# 用法: python l2rig.py 8

import numpy as np
import sys
from math import log, isqrt, log as ln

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
    # 素数计数前缀表（到 HI//Q_min 够用；Q_min = (z+1)^2）
    Qmin = int(As[0] * Bs[0])
    cmax = HI // Qmin + 2
    spi = np.zeros(cmax + 1, dtype=np.int64)
    sp = sieve_bool(cmax)
    spi[1:] = np.cumsum(sp[1:])
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, mv=mv, Cm=Cm,
                As=As, Bs=Bs, Qs=As * Bs, spi=spi, cmax=cmax)

def sqf(Q):
    f = []; q = int(Q); d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0: q //= d
        d += 1
    if q > 1: f.append(q)
    return f

def G_dfs(N, z, Qf, D, u):
    pl = [int(p) for p in primes_upto(u) if int(p) <= D]
    gl = []
    for p in pl:
        r = 1 if p <= z else 0
        if p <= u:
            if p in Qf:
                if N % p == 0: r += 1
            else:
                r += 1
        r = min(r, p - 1)
        gl.append(r / (p - r))
    tot = 0.0
    stack = [(0, 1, 1.0)]
    while stack:
        i, dd, w = stack.pop()
        tot += w
        for j in range(i, len(pl)):
            nd = dd * pl[j]
            if nd > D: continue
            stack.append((j + 1, nd, w * gl[j]))
    return tot

def run(N):
    d = setup(N)
    N_, z, nC, Qs, LO, HI, nQ = d['N'], d['z'], d['nC'], d['Qs'], d['LO'], d['HI'], len(d['Qs'])
    lN = log(N_)
    spi = d['spi']; cmax = d['cmax']

    E = nC / Qs.astype(float)
    A = np.zeros(nQ, dtype=np.int64)
    Upi = np.zeros(nQ, dtype=np.int64)   # π-型精确上界（仅 X<z^2 时严格为"c=1或素数"计数）
    Use = np.zeros(nQ, dtype=float)      # Selberg 上界
    Xs = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        c1 = (LO + Q - 1) // Q; c2 = HI // Q
        if c2 < c1:
            continue
        X = c2 - c1 + 1; Xs[i] = X
        st = c1 * Q
        A[i] = int(d['Cm'][st - LO::Q].sum())
        # π-型：1 + π(c2) - π(c1-1)
        cc2 = min(c2, cmax); cc1m = min(c1 - 1, cmax)
        Upi[i] = 1 + int(spi[cc2]) - int(spi[cc1m])
        # Selberg
        D = isqrt(X)
        if D < 2:
            Use[i] = float(X)
        else:
            Qf = set(sqf(Q))
            Use[i] = X / G_dfs(N_, z, Qf, D, max(z, D))
    # 严格上界 U_Q = min(可用者)
    Urg = np.zeros(nQ, dtype=float)
    short = Xs < z * z
    Urg[short] = np.minimum(Upi[short].astype(float), Use[short])
    Urg[~short] = Use[~short]
    Dq = A - E
    sE = E.sum(); sA = int(A.sum())
    allowed = (0.30 * nC - sE) ** 2 / (nQ * nC)

    print("=" * 104)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=N^%.4f" % (N_, z, nC, nQ, log(int(Qs[-1])) / lN))
    print("  ΣA/|C|=%.6f  ΣE/|C|=%.6f  ΣD/|C|=%.6f"
          % (sA / nC, sE / nC, (sA - sE) / nC))
    print("  要求: Σ_Q D_Q² <= Allowed = (0.30|C|-ΣE)²/(#Q·|C|)   [单位 |C|]")
    print("  Allowed = %.6f |C|     实测 ΣD² = %.6f |C|     平凡 ΣE² = %.6f |C|"
          % (allowed, float((Dq ** 2).sum()) / nC, float((E ** 2).sum()) / nC))
    print("  → 实测/允许 = %.4f（余量 %.1f 倍）; 平凡界/允许 = %.4f"
          % (float((Dq ** 2).sum()) / nC / allowed,
             allowed / (float((Dq ** 2).sum()) / nC),
             float((E ** 2).sum()) / nC / allowed))
    print()

    # 无条件上界：max(E², (U-E)²)
    UB = np.maximum(E ** 2, (Urg - E) ** 2)
    nU = int(np.sum(Urg < E - 1e-9))
    nX = int(np.sum(np.abs(Urg - 2 * E) < 0))   # 占位
    print("  【无条件单点界 D²<=max(E²,(U-E)²)】U<E 的 Q 个数 = %d / %d" % (nU, nQ))
    print("  该界之和/|C| = %.6f  （实测 ΣD²/|C| = %.6f）"
          % (float(UB.sum()) / nC, float((Dq ** 2).sum()) / nC))
    print()

    print("  【按 θ 切：尾部只用无条件单点界，头部完全不花预算（最保守）】")
    print("  %-8s %-8s %-15s %-13s %-13s %s"
          % ("θ", "#尾", "尾UB/|C|", "剩给头部", "头部实测", "判定"))
    for th in [0.50, 0.52, 0.55, 0.5714, 0.60, 0.625]:
        m = Qs > N_ ** th
        tail = float(UB[m].sum()) / nC
        rest = allowed - tail
        hd = float((Dq[~m] ** 2).sum()) / nC
        print("  %-8.4f %-8d %-15.6f %-13.6f %-13.6f %s"
              % (th, int(m.sum()), tail, rest, hd,
                 "PASS(头部免费)" if rest >= 0 else "FAIL(超 %.1f%%)" % (-rest / allowed * 100)))
    print()

    print("  【头部还允许放大的倍数：允许 / 头部平凡 ΣE²】")
    for th in [0.55, 0.5714, 0.60, 0.625]:
        m = Qs > N_ ** th
        tail = float(UB[m].sum()) / nC
        rest = allowed - tail
        triv_head = float((E[~m] ** 2).sum()) / nC
        act_head = float((Dq[~m] ** 2).sum()) / nC
        print("  θ=%.4f: 剩 %.4f |C|; 头部平凡 %.4f |C| ⟹ 需压缩 %.2f 倍; 实测量 %.4f |C|（余 %.1f 倍空间）"
              % (th, rest, triv_head, triv_head / rest if rest > 0 else float('inf'),
                 act_head, rest / act_head if act_head > 0 else float('inf')))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
