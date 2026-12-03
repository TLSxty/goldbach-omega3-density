# l2rig2.py —— 完全严格的版本：每个 Q 只用 p <= X_Q 的素数筛（区间型筛法的自然极限）
#
# 定理式陈述（本脚本数值验证的部分）：
#   对每个 Q ∈ S，令 c1 = ceil(LO/Q), c2 = floor(HI/Q), X = c2-c1+1。
#   定义
#       T_Q = { c ∈ [c1,c2] : c 不含 <=z 的素因子,  N-Qc 不含 <=min(X,y0) 的素因子 }
#   则（纯逻辑）
#       (i)  A_Q <= |T_Q|                    因为 N-Qc 是素数 => 不含任何 <=N-Qc 的素因子
#       (ii) |T_Q| 只依赖 c 在长度 X 的区间上的同余分布 —— 可用初等筛法直接算出
#   于是
#       Σ_Q A_Q <= Σ_{Q∈flex} E_Q + Σ_{Q∈尾} |T_Q|
#   只要右边 <= 0.30|C| 即证 P3 <= 3/10（flex 用 AP 主项，需 BV 级别的定理）。
#
# 这里 y0 取 1e9（等价于"筛到 X"），ded 全空 —— 完全严格，没有任何"精确扣除"的技巧。
#
# 用法: python l2rig2.py 8 [9]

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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Cm=Cm, As=As, Bs=Bs, Qs=As * Bs,
                pp=pp, isp=isp)

def T_bound(d, Q, QCACHE):
    """严格上界 |T_Q|：把 c 区间用 p <= X 全部筛一遍"""
    N_, z, LO, HI = d['N'], d['z'], d['LO'], d['HI']
    Q = int(Q)
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0
    X = c2 - c1 + 1
    Qf = QCACHE[Q]
    ok = np.ones(X, dtype=bool)
    for p in d['pp']:
        p = int(p)
        if p > X: break
        if p <= z:
            st = (-c1) % p
            if st < X: ok[st::p] = False
        if p in Qf:
            # p | Q：若 p | N 则全部排除；否则 N-Qc ≡ N ≢ 0，无约束
            if N_ % p == 0:
                return 0
        else:
            r = (N_ % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
    return int(ok.sum())

def run(N):
    d = setup(N)
    N_, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    nQ = len(Qs); LO, HI = d['LO'], d['HI']
    print("=" * 106)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f"
          % (N_, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N_)))

    A = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(d['Cm'][st - LO::Q].sum())
    E = nC / Qs.astype(float)

    QCACHE = {}
    for Q in Qs:
        Q = int(Q)
        if Q not in QCACHE: QCACHE[Q] = set(fact_simple(Q))

    U = np.zeros(nQ, dtype=np.int64)
    for i in range(nQ):
        U[i] = T_bound(d, int(Qs[i]), QCACHE)

    bad = int((U < A).sum())
    print("  ΣE/|C|=%.6f  ΣA/|C|=%.6f  ΣU/|C|=%.6f  U/A=%.3f  违反(U<A)=%d"
          % (E.sum() / nC, A.sum() / nC, U.sum() / nC, U.sum() / max(1, A.sum()), bad))
    if bad:
        i = int(np.nonzero(U < A)[0][0])
        print("  !! 反例 Q=%d  A=%d  U=%d" % (Qs[i], A[i], U[i]))
    print()
    print("  %-8s %-7s %-7s %-14s %-14s %-14s %-10s %s"
          % ("θ", "#flex", "#尾", "ΣE_flex/|C|", "ΣU_尾/|C|", "合计/|C|", "余量", "判定"))
    best = None
    for th in [0.50, 0.525, 0.55, 0.5714, 0.60, 0.625, 0.65]:
        flex = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** (th / 2.0))
        tail = ~flex
        he = float(E[flex].sum()) / nC
        tu = float(U[tail].sum()) / nC
        tot = he + tu
        print("  %-8.4f %-7d %-7d %-14.6f %-14.6f %-14.6f %-10.4f %s"
              % (th, int(flex.sum()), int(tail.sum()), he, tu, tot, 0.30 - tot,
                 "PASS" if tot <= 0.30 else "FAIL"))
        if tot <= 0.30 and (best is None or th < best): best = th
    print()
    if best is not None:
        print("  ★ 严格可行的最小 AP 水平 θ* = %.4f（BV=0.5 无条件够用）" % best)
    else:
        print("  ★ θ<=0.65 内无解")
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
