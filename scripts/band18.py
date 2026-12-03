# -*- coding: utf-8 -*-
"""
band18：形状 B 的二维 Selberg 上界，在 D 策略空间上取最紧，判定纯筛路线的真实天花板。

bound_Q(D) = X_Q / G_Q(D)   D <= X_Q
G_Q(D) = sum_{d<D, d|P(Z2)} mu^2(d) prod_{p|d} rho_p/(p-rho_p)
  rho_p = 2  (p <= z1, p 不整除 N)
  rho_p = 1  (z1 < p <= Z2)
"""
import sys
import numpy as np


def sieve(n):
    isp = np.ones(n + 1, dtype=bool)
    isp[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if isp[i]:
            isp[i * i::i] = False
    return isp


def run(N):
    LO, HI = N // 3 + 1, 2 * N // 3
    z = int(round(N ** 0.2))
    isp = sieve(HI)
    pl = [int(x) for x in np.nonzero(isp)[0]]

    mf = np.zeros(HI + 1, dtype=np.int64)
    for q in [p for p in pl if p <= z]:
        sl = mf[q::q]
        sl[sl == 0] = q
    rgh = (mf == 0) | (mf > z)
    idx = np.arange(LO, HI + 1)
    C = isp[N - idx] & rgh[idx]
    nC = int(C.sum())
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    AMAX = int((2 * N / 3.0) ** (1.0 / 3.0)) + 5
    BMAX = int((2 * N / (3.0 * (z + 1))) ** 0.5) + 5
    A = [p for p in pl if z < p <= AMAX]
    Bp = [p for p in pl if z < p <= BMAX]
    Z2 = int((2 * N / 3.0) ** 0.5) + 1

    rows = []
    for a in A:
        for b in Bp:
            if b < a:
                continue
            Q = a * b
            if Q * b >= 2 * N // 3:
                continue
            B = (2 * N // 3) // Q
            clo = max(b, N // (3 * Q) + 1)
            if clo > B:
                continue
            rows.append((np.log(Q) / np.log(N), B - clo + 1, Q, a, b, B))
    rows.sort()
    print("pairs=%d" % len(rows))

    z1s = sorted(set(int(int(r[5]) ** 0.5) for r in rows))
    DMAX = max(int(r[1]) for r in rows)
    ptab = [p for p in pl if p <= min(DMAX, Z2)]
    print("z1 in [%d,%d] distinct=%d DMAX=%d" % (z1s[0], z1s[-1], len(z1s), DMAX))

    Gtab = {}
    for z1 in z1s:
        f = np.zeros(DMAX + 2)
        f[1] = 1.0
        for p in ptab:
            if p <= z1:
                rho = 1.0 if N % p == 0 else 2.0
            else:
                rho = 1.0
            if p <= rho:
                continue
            w = rho / (p - rho)
            k = DMAX // p
            if k < 1:
                break
            ii = np.arange(k, 0, -1)
            f[ii * p] += f[ii] * w
        Gtab[z1] = np.cumsum(f)

    # 4 个固定策略 + 逐 Q 取 min
    strats = ["z1", "4z1", "16z1", "min(Z2,X)", "X"]
    totals = {s: 0.0 for s in strats}
    total_min = 0.0
    per_theta = []
    for (th, X, Q, a, b, B) in rows:
        z1 = int(int(B) ** 0.5)
        G = Gtab[z1]
        cand = []
        for s in strats:
            if s == "z1":
                D = z1
            elif s == "4z1":
                D = 4 * z1
            elif s == "16z1":
                D = 16 * z1
            elif s == "min(Z2,X)":
                D = min(Z2, X)
            else:
                D = X
            D = max(2, min(int(D), DMAX))
            g = float(G[D - 1])
            v = X / g if g > 0 else float(X)
            cand.append(v)
            totals[s] += v
        total_min += min(cand)
        per_theta.append((th, X, min(cand)))

    print("\n%-12s %14s %s" % ("D 策略", "bound/|C|", ""))
    for s in strats:
        print("%-12s %14.6f %s" % (s, totals[s] / nC, "PASS" if totals[s] / nC <= 0.30 else ""))
    print("%-12s %14.6f %s" % ("MIN(全取min)", total_min / nC, "PASS" if total_min / nC <= 0.30 else ""))

    print("\n%14s %8s %12s %12s" % ("theta", "pairs", "exact", "bound_min"))
    for lo_, hi_ in [(0.40, 0.45), (0.45, 0.50), (0.50, 0.55), (0.55, 0.60), (0.60, 0.65)]:
        sel = [i for i, (th, X, v) in enumerate(per_theta) if lo_ < th <= hi_]
        if not sel:
            continue
        print("%14s %8d %12.6f %12.6f"
              % ("(%.2f,%.2f]" % (lo_, hi_), len(sel),
                 sum(0 for _ in sel) / nC,
                 sum(per_theta[i][2] for i in sel) / nC))


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))
