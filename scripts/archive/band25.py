# -*- coding: utf-8 -*-
"""band25: 扫描筛水平 z 与筛深度 D，看纯 Selberg 是否存在 z 使总量 <= 0.30"""
import sys, math, numpy as np

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return s

def run(N):
    z = int(round(N ** 0.2)); LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve(HI); idx = np.arange(LO, HI + 1)
    mf = np.zeros(HI - LO + 1, dtype=np.int32)
    for p in np.nonzero(sieve(z))[0]:
        p = int(p)
        if p < 2: continue
        sl = mf[((-LO) % p)::p]; sl[sl == 0] = p
    rgh = (mf == 0) | (mf > z)
    # 注意：mf/rgh 用「位置」索引 (m-LO)，isp 用「数值」索引，故 rgh 不再套 idx
    C = isp[N - idx] & rgh; nC = int(C.sum()); Cidx = np.nonzero(C)[0]
    Z2 = int((2 * N // 3) ** 0.5) + 1
    pairs = []
    for a in range(z + 1, int((2 * N / 3) ** (1 / 3)) + 5):
        if not isp[a]: continue
        for b in range(a, int((2 * N / (3 * (z + 1))) ** 0.5) + 5):
            if not isp[b]: continue
            Q = a * b; Bh = (2 * N // 3) // Q; clo = max(b, N // (3 * Q) + 1)
            X = Bh - clo + 1
            if X <= 0: continue
            th = math.log(Q) / math.log(N)
            mcut = Q * b - LO
            mcnt = nC - int(np.searchsorted(Cidx, mcut, side="right"))
            main = mcnt / float((a - 1) * (b - 1)) / nC
            pairs.append((th, X, Q, a, b, main))
    print("N=%d z=%d |C|=%d pairs=%d" % (N, z, nC, len(pairs)))
    sm = np.nonzero(sieve(Z2))[0]
    sm = [int(p) for p in sm if p >= 2]
    for zs in (50, 100, 300, 1000, 3000, Z2):
        tot = 0.0; ss = []
        for (th, X, Q, a, b, main) in pairs:
            D = int(min(X, zs * zs))
            D = max(D, 2)
            f = np.zeros(D + 1); f[1] = 1.0
            for p in sm:
                if p > D: break
                r = 1.0 if (N % p == 0 or Q % p == 0) else 2.0
                if p <= r: continue
                w = r / (p - r); k = D // p
                if k < 1: break
                ii = np.arange(k, 0, -1); f[ii * p] += f[ii] * w
            G = float(f[1:].sum())
            if G <= 0: continue
            tot += X / G / nC
            ss.append(math.log(D) / math.log(zs))
        print("  z_sieve=%6d  D=min(X,z^2)  bound/|C| = %.6f  (%.3f x 门槛)  mean_s=%.3f"
              % (zs, tot, tot / 0.30, float(np.mean(ss)) if ss else 0))
    return pairs

run(int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 8)
