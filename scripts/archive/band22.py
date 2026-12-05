# -*- coding: utf-8 -*-
"""
band22.py —— 纯 Selberg 筛的真实天花板（逐 Q 取自己的 z1=sqrt(B) 与最大可用 D）

目的：band18 的 MIN=0.360 与 band20 的 G*Pi 比值（0.486-0.611）互相矛盾。
本脚本用 band20 一致的口径重算：
  对每个 Q=ab：
    z1  = floor(sqrt(B_Q)) + 1        # c 的筛水平上限（c <= B）
    Z2  = floor(sqrt(2N/3)) + 1       # N-Qc 的筛水平上限
    Pi  = prod_{p<=z1}(1-rho_p/p) * prod_{z1<p<=Z2}(1-1/p)
    G   = sum_{d<D} mu^2(d) prod_{p|d} rho_p/(p-rho_p)
  bound = X / G(D*)，D* = min(X, MAXD)
输出：sum(X*Pi)/|C|、sum(X/G)/|C|、sum 精确值、逐 theta 分档、以及取 min 的天花板。
"""
import sys, math
import numpy as np


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def run(N, MAXD=200000):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve(HI)
    idx = np.arange(LO, HI + 1)

    mf = np.zeros(HI + 1, dtype=np.int32)
    for p in range(2, int(HI ** 0.5) + 1):
        if mf[p] == 0:
            sl = mf[p::p]
            sl[sl == 0] = p
    rgh = (mf == 0) | (mf > z)

    Cm = isp[N - idx] & rgh[idx]
    nC = int(Cm.sum())
    Cidx = np.nonzero(Cm)[0]

    Z2 = int(math.isqrt(2 * N // 3)) + 1
    pl = np.nonzero(sieve(Z2))[0]
    pl = pl[pl >= 2]
    AMAX = int((2 * N / 3) ** (1 / 3)) + 5
    A = [p for p in pl if z < p <= AMAX]
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 5
    Bp = [p for p in pl if z < p <= BMAX]

    rows = []
    for a in A:
        for b in Bp:
            if b < a:
                continue
            Q = a * b
            if Q * b >= 2 * N // 3:
                continue
            Bq = (2 * N // 3) // Q
            clo = N // (3 * Q) + 1
            if clo < b:
                clo = b
            if clo > Bq:
                continue
            X = Bq - clo + 1
            th = math.log(Q) / math.log(N)
            z1 = int(math.isqrt(Bq)) + 1
            rows.append((th, Q, a, b, Bq, clo, X, z1))

    # ---- 精确计数（形状 A：c 粗糙；形状 B：c 素）----
    sumA = 0
    sumB = 0
    for (th, Q, a, b, Bq, clo, X, z1) in rows:
        cc = np.arange(clo, Bq + 1)
        ok = (mf[cc] == 0) | (mf[cc] > z)
        sumA += int((ok & isp[N - Q * cc]).sum())
        sumB += int((isp[cc] & isp[N - Q * cc]).sum())

    # ---- G(z1, D) 的 DP + 缓存 ----
    cache = {}

    def GE(z1, D):
        key = (z1, D)
        if key in cache:
            return cache[key]
        f = np.zeros(D + 1)
        f[1] = 1.0
        for p in pl:
            if p > D:
                break
            if p <= z1:
                rho = 1.0 if N % p == 0 else 2.0
            else:
                rho = 1.0
            if p <= rho:
                continue
            w = rho / (p - rho)
            k = D // p
            if k < 1:
                break
            ii = np.arange(k, 0, -1)
            f[ii * p] += f[ii] * w
        g = float(np.cumsum(f)[D])
        cache[key] = g
        return g

    def PiF(z1):
        key = ("pi", z1)
        if key in cache:
            return cache[key]
        v = 1.0
        for p in pl:
            if p <= z1:
                rho = 1.0 if N % p == 0 else 2.0
            else:
                rho = 1.0
            if p <= rho:
                continue
            v *= (1.0 - rho / p)
        cache[key] = v
        return v

    sumPerf = 0.0
    sumBest = 0.0
    bandP = {}
    bandB = {}
    bandX = {}
    for (th, Q, a, b, Bq, clo, X, z1) in rows:
        Pi = PiF(z1)
        sumPerf += X * Pi
        D = min(X, MAXD, Z2)
        g = GE(z1, D) if D >= 2 else 1.0
        best = X / g if g > 0 else float(X)
        sumBest += best
        k = round(th, 2)
        bandP[k] = bandP.get(k, 0.0) + X * Pi
        bandB[k] = bandB.get(k, 0.0) + best
        bandX[k] = bandX.get(k, 0.0) + X

    print("N=%d z=%d |C|=%d pairs=%d" % (N, z, nC, len(rows)))
    print("Z2=%d  primes<=Z2: %d" % (Z2, len(pl)))
    print("精确(A: c粗糙&p素) /|C| = %.6f" % (sumA / nC))
    print("精确(B: c素&p素)   /|C| = %.6f   <-- P3 真值" % (sumB / nC))
    print("PERFECT X*Pi /|C|  = %.6f" % (sumPerf / nC))
    print("BEST    X/G  /|C|  = %.6f   (放大 %.3f 倍 vs PERF)" % (sumBest / nC, sumBest / sumPerf))
    print()
    print("  theta   X/|C|    PERF/|C|  BEST/|C|")
    for k in sorted(bandX):
        print("  %.2f  %8.3f  %9.4f  %9.4f" % (k, bandX[k] / nC, bandP[k] / nC, bandB[k] / nC))


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))
