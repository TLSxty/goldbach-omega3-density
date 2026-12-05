# l2check.py —— 核验 l2final2 的严格界是否真的成立（自检脚本）
#
# 三件事：
#  (1) G(D) 的两条独立算法互验：递归枚举 vs 暴力枚举 d
#  (2) 逐 Q 检查 X/G(D) >= F_Q(真值)（若出现 X/G < F，说明"界"不成立，代码有错）
#  (3) 统计 X_Q < z^2 的 Q 占多少权重（短区间比例）
#
# 用法: python l2check.py 8

import numpy as np
import sys
from math import log, isqrt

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

def sqf(Q):
    f = []; q = int(Q); d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0: q //= d
        d += 1
    if q > 1: f.append(q)
    return f

def rho_of(N, z, Qf, Nmod, p, y):
    r = 0
    if p <= z: r += 1
    if p <= y:
        if p in Qf:
            if Nmod.get(p, N % p) == 0: r += 1
        else:
            r += 1
    return min(r, p - 1)

def G_dfs(z, Qf, N, D, u):
    pl = [int(p) for p in primes_upto(u) if int(p) <= D]
    gl = []
    for p in pl:
        rr = rho_of(N, z, Qf, {}, p, u)
        gl.append(rr / (p - rr))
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

def G_brute(z, Qf, N, D, u):
    # 暴力：枚举所有 d<=D 的平方自由数，检查素因子<=u，累乘 g
    pl = [int(p) for p in primes_upto(u)]
    tot = 0.0
    for dd in range(1, D + 1):
        m = dd; ok = True; w = 1.0; idx = 0
        t = dd
        for p in pl:
            if p * p > t: break
            if t % p == 0:
                t //= p
                if t % p == 0: ok = False; break
                rr = rho_of(N, z, Qf, {}, p, u)
                w *= rr / (p - rr)
        if not ok: continue
        if t > 1:
            if t > u: continue
            rr = rho_of(N, z, Qf, {}, t, u)
            w *= rr / (t - rr)
        tot += w
    return tot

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
    N_, z, nC, Qs = d['N'], d['z'], d['nC'], d['Qs']
    print("=" * 90)
    print("N=%.0e z=%d |C|=%d #Q=%d" % (N_, z, nC, len(Qs)))

    # (1) G 两法互验（取 5 个代表 Q）
    print("\n(1) G(D) 两法互验：")
    idxs = [0, len(Qs)//4, len(Qs)//2, 3*len(Qs)//4, len(Qs)-1]
    for i in idxs:
        Q = int(Qs[i])
        c1 = (d['LO'] + Q - 1) // Q; c2 = d['HI'] // Q
        X = c2 - c1 + 1
        D = isqrt(X); u = max(z, D)
        Qf = set(sqf(Q))
        g1 = G_dfs(z, Qf, N_, D, u)
        g2 = G_brute(z, Qf, N_, D, u)
        print("  Q=%-8d X=%-7d D=%-4d u=%-4d  G_dfs=%.6f  G_brute=%.6f  差=%.2e"
              % (Q, X, D, u, g1, g2, abs(g1 - g2)))

    # (2)(3) 逐 Q 检查 + 短区间统计
    viol = 0; worst = (0, 0, 0.0, 0.0)
    sumX_short = 0.0; sumX_long = 0.0
    n_short = 0
    sumB_short = 0.0; sumB_long = 0.0
    for i, Q in enumerate(Qs):
        Q = int(Q)
        c1 = (d['LO'] + Q - 1) // Q; c2 = d['HI'] // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        D = isqrt(X); u = max(z, D)
        Qf = set(sqf(Q))
        best = X
        for y in [z, 2*z, 4*z, 8*z, 16*z, D]:
            y = int(min(max(y, z), D))
            g = G_dfs(z, Qf, N_, D, y)
            v = X / g
            if v < best: best = v
        F = F_exact(d, Q, min(D, max(z, D)))
        if best < F - 1e-9:
            viol += 1
            rel = (F - best) / max(F, 1)
            if rel > worst[2]: worst = (Q, X, best, F)
        if X < z * z:
            n_short += 1; sumX_short += X; sumB_short += best
        else:
            sumX_long += X; sumB_long += best

    print("\n(2) 界成立性检查：X/G < F 的 Q 个数 = %d / %d" % (viol, len(Qs)))
    if viol: print("    最坏一例：Q=%d X=%d bound=%.2f F=%.2f" % worst)

    print("\n(3) 短区间统计（X < z^2 = %d）：" % (z*z))
    print("    X<z^2 : %d 个 Q, ΣX/|C| = %.4f, Σbound/|C| = %.4f"
          % (n_short, sumX_short / nC, sumB_short / nC))
    print("    X>=z^2: %d 个 Q, ΣX/|C| = %.4f, Σbound/|C| = %.4f"
          % (len(Qs) - n_short, sumX_long / nC, sumB_long / nC))
    print("    合计 Σbound/|C| = %.6f" % ((sumB_short + sumB_long) / nC))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
