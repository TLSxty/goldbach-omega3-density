# l2sharp.py —— 收紧可证尾界：短区间用精确小筛 + 大素数命中扣除
#
# 问题：l2flex.py 的尾界 U_Q 对尾部模数给出 U/A ≈ 9，浪费了 N-Qc 的素性信息。
#
# 关键观察：对 Q 使得 c 区间长度 X_Q = c2-c1+1 满足 X_Q < z^2，
#   「c z-粗糙」 <=> 「c = 1 或 c 是素数」
#   于是 A_Q = #{c ∈ [c1,c2] : (c=1 或 c 素) 且 N-Qc 素}
#          <= #{c ∈ [c1,c2] : c z-粗糙 且 N-Qc y-粗糙}        （y = ∞ 时是精确的 F_Q）
#
# 更有用的是：当 X_Q 不太大（比如 <= 2e5）时，可以直接开一个长度 X_Q 的布尔数组，
# 把「c 的小素数条件」和「N-Qc 的小素数条件」用 O(X log log) 精确筛掉 —— 这不是界，
# 是精确计数 N0_Q = #{c : c 避开 p<=min(y,X) 的全部排除类}。
# 剩下的只有 p ∈ (X, y] 这些「比区间还长的素数」：每个这样的 p 在区间内至多命中 1 个 c，
# 所以可以从 N0_Q 里精确扣除命中的不同 c 的个数 —— 仍然是有效上界，且几乎不浪费。
#
# 结果：U2_Q <= N0_Q - #{c : ∃p ∈ (X,y], c ≡ N*Q^{-1} (mod p), c ∈ 存活集}
#       且 U2_Q >= A_Q（有效上界）
#
# 判据：Σ_{Q∈flex} E_Q + Σ_{Q∈尾} U2_Q <= 0.30 |C|
#
# 用法: python l2sharp.py 8 [9]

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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, Cm=Cm,
                As=As, Bs=Bs, Qs=As * Bs, pp=pp)

def U2_of(d, Q, y, XCAP=200000):
    """返回 (上界, 类型说明)。上界 >= A_Q 恒成立。"""
    N_, z, LO, HI = d['N'], d['z'], d['LO'], d['HI']
    Q = int(Q)
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0.0, 'empty'
    X = c2 - c1 + 1
    Qf = set(fact_simple(Q))
    # 大区间：退回 Selberg（这类 Q 少，且 Q 小、AP 覆盖得到）
    if X > XCAP:
        # 用平凡界 X（保守但有效）
        return float(X), 'triv'
    ok = np.ones(X, dtype=bool)
    u_small = min(y, X)
    # 小素数条件
    for p in d['pp']:
        p = int(p)
        if p > u_small: break
        if p <= z:
            # c ≡ 0 (mod p)
            st = (-c1) % p
            if st < X: ok[st::p] = False
        # N - Qc ≡ 0 (mod p)  <=>  c ≡ N*Qinv (mod p)
        if p <= y:
            if p in Qf:
                if N_ % p == 0:
                    # 与 c≡0 同一类（p<=z 时已处理）；p>z 时无 c≡0 条件，此处单独处理
                    if p > z:
                        st = (-c1) % p
                        if st < X: ok[st::p] = False
                # p|Q 且 p∤N：N-Qc ≡ N ≢ 0，无约束
            else:
                r = (N_ % p) * pow(Q % p, p - 2, p) % p
                st = (r - c1) % p
                if st < X: ok[st::p] = False
    n0 = int(ok.sum())
    # 大素数命中扣除：p ∈ (X, y]
    hit = set()
    if X >= z:
        for p in d['pp']:
            p = int(p)
            if p <= X: continue
            if p > y: break
            if p in Qf:
                if N_ % p != 0: continue
                r = 0
            else:
                r = (N_ % p) * pow(Q % p, p - 2, p) % p
            # 唯一候选 c ∈ [c1,c2] 满足 c ≡ r (mod p)
            cc = c1 + ((r - c1) % p)
            if cc <= c2:
                idx = cc - c1
                if ok[idx]: hit.add(int(idx))
    return float(n0 - len(hit)), ('exact' if len(hit) == 0 else 'ded')

def run(N, yexp=0.30):
    d = setup(N)
    N_, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    nQ = len(Qs); LO, HI = d['LO'], d['HI']
    y = max(z + 1, int(N_ ** yexp))
    print("=" * 108)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f  y=N^%.2f=%d"
          % (N_, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N_), yexp, y))

    A = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(d['Cm'][st - LO::Q].sum())
    E = nC / Qs.astype(float)

    U = np.zeros(nQ); kind = [None] * nQ
    for i in range(nQ):
        U[i], kind[i] = U2_of(d, Qs[i], y)
    bad = int((U < A).sum())
    print("  ΣE/|C|=%.6f  ΣA/|C|=%.6f  ΣU2/|C|=%.6f  U2/A=%.3f  违反(U<A)=%d  triv=%d"
          % (E.sum() / nC, A.sum() / nC, U.sum() / nC,
             U.sum() / A.sum(), bad, kind.count('triv')))
    print()
    print("  %-8s %-7s %-7s %-14s %-14s %-14s %-10s %s"
          % ("θ", "#flex", "#尾", "ΣE_flex/|C|", "ΣU2_尾/|C|", "合计/|C|", "余量", "判定"))
    best = None
    for th in [0.50, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70]:
        flex = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** (th / 2.0))
        tail = ~flex
        he = float(E[flex].sum()) / nC
        tu = float(U[tail].sum()) / nC
        tot = he + tu
        ok = "PASS" if tot <= 0.30 else "FAIL"
        print("  %-8.4f %-7d %-7d %-14.6f %-14.6f %-14.6f %-10.4f %s"
              % (th, int(flex.sum()), int(tail.sum()), he, tu, tot, 0.30 - tot, ok))
        if tot <= 0.30 and (best is None or th < best): best = th
    print()
    if best is not None:
        print("  ★ 最小可行 AP 水平 θ* = %.4f   （BV=0.5 BFI=0.5714 Maynard=0.6 Lichtman-Pascadi=0.625）" % best)
    else:
        print("  ★ θ<=0.70 内无解")
    print()
    # 诊断：尾部的浪费倍数按 X 分档
    flex6 = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** 0.3125)
    tail = ~flex6
    idx = np.nonzero(tail)[0]
    print("  θ=0.625 尾部浪费诊断（按区间长度 X 分档）")
    print("  %-16s %-8s %-13s %-13s %-9s" % ("X 范围", "#Q", "ΣA/|C|", "ΣU2/|C|", "U2/A"))
    for lo_, hi_ in [(0, 40), (40, 100), (100, 300), (300, 1000), (1000, 10**9)]:
        sel = [i for i in idx if lo_ <= (HI // int(Qs[i]) - (LO + int(Qs[i]) - 1) // int(Qs[i]) + 1) < hi_]
        if not sel: continue
        sa = float(A[sel].sum()) / nC; su = float(U[sel].sum()) / nC
        print("  %-16s %-8d %-13.6f %-13.6f %-9.2f"
              % ("[%d,%d)" % (lo_, hi_), len(sel), sa, su, su / sa if sa > 0 else float('inf')))
    print()

if __name__ == "__main__":
    args = sys.argv[1:] or ["8"]
    for a in args:
        run(10 ** int(a))
