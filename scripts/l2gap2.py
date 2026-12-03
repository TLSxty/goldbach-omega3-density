# l2gap2.py —— 核对区域 A：X·Π 到底是不是有效的 Selberg 上界？
#
# 疑点：Selberg 上界筛的标准形式是
#       #{c in I_Q : (c,P)=1, 第二条件} <= X/G(D) * (1+o(1)),  D <= sqrt(X)
# 而  X/G(D) = X*Π * (G(inf)/G(D))，且 G(D) < G(inf)  ==>  X/G(D) > X*Π。
# 也就是说 X*Π 是 e^gamma 级别的【低估】，不能直接当上界用。
# 本脚本对区域 A（X >= z^2）的每个 Q 精确算 G(D)，输出真实比值。
#
# 用法: python l2gap2.py 8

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

def G_dfs(N, z, Qf, D, u):
    """精确枚举平方自由 d<=D, d|P(u)，累加 g(d)=prod rho_p/(p-rho_p)"""
    pl = [int(p) for p in primes_upto(u) if p <= D]
    gl = []
    for p in pl:
        if p in Qf:
            r = 0 if N % p != 0 else p     # p|Q: p|N 则全排除，否则无排除
        else:
            r = 1 if (p <= z and N % p == 0) else (2 if p <= z else 1)
        if r >= p: return 0.0, -1              # 全部排除
        gl.append(r / (p - r))
    tot = 0.0
    stack = [(0, 1, 1.0)]
    while stack:
        i, prod, w = stack.pop()
        tot += w
        for j in range(i, len(pl)):
            np_ = prod * pl[j]
            if np_ > D: break
            stack.append((j + 1, np_, w * gl[j]))
    return tot, len(pl)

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

    print("=" * 100)
    print("N=%.0e z=%d |C|=%d  z^2=%d" % (N, z, nC, z * z))
    print("区域 A = { Q : X_Q >= z^2 }   （这是唯一能用 Selberg 的区域）")
    print()

    rows = []
    for (a, b) in tri:
        Q = a * b
        c1 = (LO + Q - 1) // Q; c2 = HI // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        if X < z * z: continue
        st = c1 * Q - LO
        A = int(Cm[st::Q].sum())
        D = int(X ** 0.5)
        Qf = set(fact_simple(Q))
        u = max(z, D)
        G, npl = G_dfs(N, z, Qf, D, u)
        if G <= 0: continue
        prod = 1.0
        for p in primes_upto(u):
            p = int(p)
            if p in Qf:
                if N % p == 0: prod = 0.0; break
                continue
            r = 1 if (p <= z and N % p == 0) else (2 if p <= z else 1)
            prod *= (1.0 - r / p)
        ideal = X * prod
        selb = X / G
        rows.append((Q, X, D, u, A, ideal, selb, selb / max(ideal, 1e-9)))

    rows.sort(key=lambda r: r[1])
    print("  %-9s %-8s %-5s %-4s %-9s %-11s %-11s %s"
          % ("Q", "X", "D", "u", "A(真值)", "X·Π", "X/G(D)", "Selberg/ideal"))
    for r in rows[:6] + rows[len(rows)//2:len(rows)//2 + 4] + rows[-6:]:
        print("  %-9d %-8d %-5d %-4d %-9d %-11.2f %-11.2f %.4f"
              % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]))
    print()

    sA = sum(r[4] for r in rows); sI = sum(r[5] for r in rows); sS = sum(r[6] for r in rows)
    nbad = sum(1 for r in rows if r[6] < r[4])
    print("  区域 A 汇总: #Q=%d  ΣA=%.1f  Σ X·Π=%.1f  Σ X/G(D)=%.1f" % (len(rows), sA, sI, sS))
    print("  ΣA/|C|=%.6f   Σ X·Π/|C|=%.6f   Σ X/G(D)/|C|=%.6f" % (sA/nC, sI/nC, sS/nC))
    print("  X·Π / ΣA = %.4f     X/G(D) / ΣA = %.4f" % (sI/sA, sS/sA))
    print("  ★ 平均膨胀因子 (X/G) / (X·Π) = %.4f    （e^gamma=1.7811 为线性筛 s=2 参照）" % (sS / sI))
    print("  ★ X/G(D) < A 的 Q 个数 = %d  （>0 说明 Selberg 界在数值上都不成立，必是 bug）" % nbad)
    print("  ★ X·Π  < A 的 Q 个数 = %d  （>0 说明 X·Π 确实不是有效上界）"
          % sum(1 for r in rows if r[5] < r[4]))

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
