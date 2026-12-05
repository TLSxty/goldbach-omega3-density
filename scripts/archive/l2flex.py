# l2flex.py —— 决定性账本：诚实的 well-factorable flex 集 + 可证的免费尾界
#
# 判据（L^1，最保守）：
#     Σ_{Q∈S} A_Q  ≤  Σ_{Q∈flex} E_Q  +  Σ_{Q∈尾} U_Q
# 其中
#   - flex(θ) = {Q ≤ N^{1/2}} ∪ {b ≤ N^{θ/2}}
#       * Q ≤ N^{1/2}：BV，无条件，对任意模数成立
#       * b ≤ N^{θ/2}：well-factorable 定理（水平 θ），因为 Q=ab 取分解 (a,b)，
#         两因子都 ≤ N^{θ/2}，故 Q = ab ≤ N^θ。BFI=4/7，Maynard=3/5，Lichtman-Pascadi=5/8
#   - 头项用 AP 主项 E_Q = |C|/Q（严格说是 E_Q + o(|C|)，误差 absorbed 进 (log N)^{-A}）
#   - 尾项用可证上界 U_Q：
#       X_Q = c2-c1+1,  c1 = ceil(LO/Q), c2 = floor(HI/Q)
#       若 X_Q < z^2  =>  c z-粗糙  <=>  c=1 或 c 是素数  =>  U_Q = 1 + π(c2) - π(c1-1)   （精确）
#       否则          =>  Selberg：U_Q = X_Q / G(D),  D = floor(sqrt(X_Q))
#
# 用法: python l2flex.py 8 9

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

def rho_of(N, z, Q, Qf, p, y):
    """c 侧与 N-Qc 侧的剩余类个数"""
    r = 0
    if p <= z: r += 1                       # c ≡ 0 (mod p)
    if p <= y:
        if p in Qf:
            if N % p == 0: pass             # 与 c≡0 重合
            else: r += 1                    # c ≡ N*Q^{-1}
        else:
            r += 1
    return min(r, p - 1)

def G_dfs(N, z, Qf, D, u):
    """G(D) = Σ_{d<=D, d 平方自由, d|P(u)} g(d),  g(p)=rho/(p-rho)"""
    pl = [int(p) for p in primes_upto(u) if p <= D]
    if not pl: return 1.0
    gl = []
    for p in pl:
        r = rho_of(N, z, 0, Qf, p, u)
        gl.append(r / (p - r))
    total = 1.0
    stack = [(0, 1, 1.0)]
    while stack:
        i, d, g = stack.pop()
        if i >= len(pl): continue
        for j in range(i, len(pl)):
            p = pl[j]; nd = d * p
            if nd > D: break
            ng = g * gl[j]
            total += ng
            stack.append((j + 1, nd, ng))
    return total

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
    spi = np.cumsum(sieve_bool(HI // (z * z) + 2))
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, Cm=Cm, spi=spi,
                As=As, Bs=Bs, Qs=As * Bs)

def pi_upto(d, x):
    if x < 2: return 0
    return int(d['spi'][int(x)])

def U_of(d, i):
    N_, z, LO, HI = d['N'], d['z'], d['LO'], d['HI']
    Q = int(d['Qs'][i])
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0, 'empty'
    X = c2 - c1 + 1
    if X < z * z:
        return 1 + pi_upto(d, c2) - pi_upto(d, c1 - 1), 'pi'
    D = int(X ** 0.5)
    u = max(z, D)
    Qf = fact_simple(Q)
    g = G_dfs(N_, z, Qf, D, u)
    if g <= 0: return float(X), 'triv'
    return X / g, 'sel'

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

    print("=" * 108)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f"
          % (N_, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N_)))
    print("  ΣE/|C|=%.6f  ΣA/|C|=%.6f   门槛 0.30|C|"
          % (E.sum() / nC, A.sum() / nC))
    print()

    # 预计算所有 Q 的可证尾界
    U = np.zeros(nQ); kind = [None] * nQ
    for i in range(nQ):
        U[i], kind[i] = U_of(d, i)
    npi = kind.count('pi'); nsel = kind.count('sel')
    print("  【可证免费尾界 U_Q】π-精确 %d 个，Selberg %d 个；ΣU/|C| = %.6f"
          % (npi, nsel, U.sum() / nC))
    print()

    print("  %-8s %-7s %-7s %-14s %-14s %-14s %-10s %s"
          % ("θ", "#flex", "#尾", "ΣE_flex/|C|", "ΣU_尾/|C|", "合计/|C|", "余量", "判定"))
    best = None
    for th in [0.50, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70]:
        flex = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** (th / 2.0))
        tail = ~flex
        he = float(E[flex].sum()) / nC
        tu = float(U[tail].sum()) / nC
        tot = he + tu
        ok = "PASS" if tot <= 0.30 else "FAIL"
        marg = 0.30 - tot
        print("  %-8.4f %-7d %-7d %-14.6f %-14.6f %-14.6f %-10.4f %s"
              % (th, int(flex.sum()), int(tail.sum()), he, tu, tot, marg, ok))
        if tot <= 0.30 and (best is None or th < best): best = th
    print()
    if best is not None:
        print("  ★ 最小可行 AP 水平 θ* = %.4f" % best)
        print("     对照：BV=0.5000  BFI=0.5714  Maynard=0.6000  Lichtman-Pascadi=0.6250  Pascadi(光滑)=0.6168")
    else:
        print("  ★ 在 θ<=0.70 内无解")
    print()
    # 诊断：头部与尾部的构成
    for th in [0.5714, 0.625]:
        flex = (Qs.astype(float) <= N_ ** 0.5) | (Bs.astype(float) <= N_ ** (th / 2.0))
        tail = ~flex
        print("  θ=%.4f 诊断：尾部 #Q=%d，其中 π-精确 %d 个；尾部 ΣA/|C|=%.6f，ΣU/|C|=%.6f，U/A=%.2f"
              % (th, int(tail.sum()),
                 sum(1 for i in np.nonzero(tail)[0] if kind[i] == 'pi'),
                 float(A[tail].sum()) / nC, float(U[tail].sum()) / nC,
                 float(U[tail].sum()) / max(1.0, float(A[tail].sum()))))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
