"""band24: 关键判决 —— 把 Selberg 的 rho 改成「全 p 取 2」（合法的超集筛），
看纯筛上界能否压到 0.30 以下。

背景：band17/18/22 对 p > z1 取 rho=1（认为 c 素时 c≡0 mod p 只有 c=p 一个点）。
      但 rho=2 依然是对超集 {p∤c, p∤(N-Qc)} 的合法筛，且更紧。
      f2.py 实测纯 dim-2 的损失 r(s≈2) ≈ 1.41-1.45，而 0.145083*1.45 = 0.210 < 0.30。
本脚本逐 Q 直接验证：bound = X/G 是否真的不小于 exact。
"""
import sys
import numpy as np


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def run(N, MAXD=10 ** 6):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve(HI)
    idx = np.arange(LO, HI + 1)
    # 最小素因子表（用于 z-粗糙）
    CMAX = HI - LO + 1
    mf = np.zeros(CMAX, dtype=np.int32)
    small = np.nonzero(sieve(z))[0]
    for p in small:
        p = int(p)
        if p < 2:
            continue
        off = (-LO) % p
        sl = mf[off::p]
        sl[sl == 0] = p
    rgh = (mf == 0) | (mf > z)
    C = isp[N - idx] & rgh
    nC = int(C.sum())
    Cidx = np.nonzero(C)[0]

    Z2 = int((2 * N // 3) ** 0.5) + 1
    pr = np.nonzero(sieve(Z2))[0]
    pr = pr[pr >= 2]

    # (z1 参数已废弃；统一 rho=2)
    AMAX = int((2 * N / 3) ** (1 / 3)) + 5
    A = [int(q) for q in np.nonzero(sieve(AMAX))[0] if q > z]
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 5
    Bp = [int(q) for q in np.nonzero(sieve(BMAX))[0] if q > z]

    print("N=%d z=%d |C|=%d  Z2=%d" % (N, z, nC, Z2))
    recs = []
    for a in A:
        for b in Bp:
            if b < a:
                continue
            Q = a * b
            B_hi = (2 * N // 3) // Q
            clo = max(b, N // (3 * Q) + 1)
            X = B_hi - clo + 1
            if X <= 0:
                continue
            th = np.log(Q) / np.log(N)
            mcut = Q * b - LO
            mcnt = nC - int(np.searchsorted(Cidx, mcut, side="right"))
            main = mcnt / float((a - 1) * (b - 1)) / nC

            cc = np.arange(clo, B_hi + 1)
            exact = int((isp[cc] & isp[N - Q * cc]).sum()) / nC

            D = min(X, MAXD, Z2)
            f = np.zeros(D + 1, dtype=np.float64)
            f[1] = 1.0
            Pi = 1.0
            for p in pr:
                p = int(p)
                # rho: p|N 或 p|Q -> 两个剩余类重合 -> 1；否则 2
                r = 1.0 if (N % p == 0 or Q % p == 0) else 2.0
                if p <= r:
                    continue
                w = r / (p - r)
                k = D // p
                if k >= 1:
                    ii = np.arange(k, 0, -1)
                    f[ii * p] += f[ii] * w
                if p <= Z2:
                    Pi *= (1.0 - r / p)
            G = float(f[1:].sum())
            bound = X / G / nC
            recs.append((th, main, bound, exact, X / nC, G, Pi, X * Pi / nC))

    summain = sum(r[1] for r in recs)
    sumbound = sum(r[2] for r in recs)
    sumexact = sum(r[3] for r in recs)
    sumperf = sum(r[7] for r in recs)
    print("pairs=%d sum_main=%.6f sum_bound=%.6f sum_exact=%.6f sum_perf=%.6f"
          % (len(recs), summain, sumbound, sumexact, sumperf))
    print("放大倍数 bound/exact = %.3f" % (sumbound / sumexact if sumexact else 0))
    print("违例（bound < exact）个数 = %d" % sum(1 for r in recs if r[2] < r[3] - 1e-12))

    print("%10s %8s %12s %12s %12s %10s" % ("theta", "pairs", "main<=L", "bound>L", "S(L)", "perf>L"))
    for L in (0.45, 0.50, 0.55, 0.60, 0.65, 0.70):
        m = sum(r[1] for r in recs if r[0] <= L)
        t = sum(r[2] for r in recs if r[0] > L)
        pf = sum(r[7] for r in recs if r[0] > L)
        n = sum(1 for r in recs if r[0] > L)
        print("%10.3f %8d %12.6f %12.6f %12.6f %10.6f" % (L, n, m, t, m + t, pf))

    best = None
    for i in range(300, 701):
        L = i / 1000.0
        S = sum(r[1] for r in recs if r[0] <= L) + sum(r[2] for r in recs if r[0] > L)
        if S <= 0.30:
            best = L
            break
    print("*** L* = %s  (对应 AP 水平 L*+0.2 = %s)" % (best, None if best is None else round(best + 0.2, 3)))


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))
