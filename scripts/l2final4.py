# -*- coding: utf-8 -*-
"""
l2final4.py   L2 链路的决定性账本（L1 已判死，这里是 L2 的唯一活路）

链路（全恒等式，无 AP 假设）：
    Sigma(A-E)^2 = SigmaA^2 - 2 SigmaAE + SigmaE^2
    Sigma|D| <= sqrt(#Q * SigmaD^2)
    SigmaA = SigmaE + SigmaD <= SigmaE + sqrt(#Q * SigmaD^2) <= 0.30 |C|
  <=> SigmaD^2 <= Allowed := (0.30|C| - SigmaE)^2 / #Q

把 SigmaD^2 按 Q 分成头部（Q <= N^theta，用第二矩定理控）与尾部（用可证上界控）：
    头: Sigma_{Q<=N^th} D_Q^2        （需要定理，但实测极小）
    尾: 两种可选上界
        (T-triv)  Sigma max(E^2, (U-E)^2)   U = 该 Q 的单点可证上界（无条件）
        (T-lam)   (lam-1)^2 * Sigma E^2     lam = 尾部的 max A_Q/E_Q（经验值，非定理）
判据：头 + 尾 <= Allowed

U_Q 的两种无条件取法：
    X=c2-c1+1 < z^2 时  c 是 z-粗糙 且 c <= X < z^2  <=>  c=1 或 c 是素数
                        => U = [c1<=1] + pi(c2) - pi(c1-1)     （精确）
    否则                Selberg: U = X / G(isqrt(X))           （无条件上界）

用法: python l2final4.py 8
      python l2final4.py 9
"""
import sys
import numpy as np
from math import isqrt

EULER = 0.5772156649015329


def sieve_bool(n):
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    n = int(n)
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


def fact_simple(q):
    f = []
    d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0:
                q //= d
        d += 1 if d == 2 else 2
    if q > 1:
        f.append(q)
    return f


def G_selberg(N, Qf, D, plist):
    """G(D) = sum_{d<=D, d 平方自由, d|P(u)} prod_{p|d} rho_p/(p-rho_p)"""
    gs = []
    Qf = set(Qf)
    for p in plist:
        p = int(p)
        if p > D:
            break
        if p in Qf:
            if N % p == 0:
                return 0.0          # 该模数整行无解
            r = 1
        else:
            r = 1 if N % p == 0 else 2
        if r >= p:
            return 0.0
        gs.append((p, r / float(p - r)))
    n = len(gs)
    tot = 1.0
    stack = [(0, 1, 1.0)]
    while stack:
        i, d, w = stack.pop()
        for j in range(i, n):
            p, g = gs[j]
            nd = d * p
            if nd > D:
                break
            nw = w * g
            tot += nw
            stack.append((j + 1, nd, nw))
    return tot


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool)
    rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
    spi = np.cumsum(isp)

    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    As, Bs, Qs = [], [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            As.append(a)
            Bs.append(int(b))
            Qs.append(a * int(b))
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Cm=Cm, spi=spi,
                As=np.array(As), Bs=np.array(Bs), Qs=np.array(Qs), pp=pp)


def measure(d):
    N, z, LO, HI = d["N"], d["z"], d["LO"], d["HI"]
    nC, Cm, spi = d["nC"], d["Cm"], d["spi"]
    Qs = d["Qs"]
    Xmax = HI // int(Qs.min()) + 2
    plist = primes_upto(max(z, isqrt(Xmax)) + 2)

    rows = []
    cache = {}
    for Q in Qs:
        Q = int(Q)
        c1 = (LO + Q - 1) // Q
        c2 = HI // Q
        X = c2 - c1 + 1
        st = Q * c1 - LO
        if X <= 0 or st >= len(Cm):
            A = 0
        else:
            A = int(Cm[st::Q].sum())
        E = nC / float(Q)
        if X < z * z:
            cnt = int(spi[c2] - spi[c1 - 1])
            if c1 <= 1:
                cnt += 1
            U = float(cnt)
        else:
            D = min(max(z, isqrt(X)), X)
            key = (Q, D)
            if key in cache:
                U = cache[key]
            else:
                G = G_selberg(N, fact_simple(Q), D, plist)
                U = (X / G) if G > 0 else float(X)
                cache[key] = U
        Dq = A - E
        rows.append((Q, A, E, Dq, U))
    return rows


def table(d, rows):
    N, nC = d["N"], d["nC"]
    rows = sorted(rows, key=lambda t: t[0])
    Qs = np.array([r[0] for r in rows], dtype=np.int64)
    A = np.array([r[1] for r in rows], dtype=float)
    E = np.array([r[2] for r in rows], dtype=float)
    Dq = np.array([r[3] for r in rows], dtype=float)
    U = np.array([r[4] for r in rows], dtype=float)

    D2 = Dq * Dq
    TRIV = np.maximum(E * E, (U - E) ** 2)
    nQ = len(rows)
    sE = E.sum()
    Allowed = (0.30 * nC - sE) ** 2 / nQ

    viol = int((U < A - 1e-9).sum())
    print("=" * 96)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Qmax=%d=N^%.4f  z^2=%d"
          % (N, d["z"], nC, nQ, Qs.max(), np.log(Qs.max()) / np.log(N), d["z"] ** 2))
    print("  sumA/|C|=%.6f  sumE/|C|=%.6f  sumE^2/|C|=%.4f  sumD^2/|C|=%.6f"
          % (A.sum() / nC, sE / nC, (E * E).sum() / nC, D2.sum() / nC))
    print("  sumTRIV/|C|=%.6f  Allowed=(0.30|C|-sumE)^2/#Q = %.6f|C|"
          % (TRIV.sum() / nC, Allowed / nC))
    print("  单点上界 U<A 的 Q 个数 = %d   （必须为 0）" % viol)
    print()

    hdr = "  %-8s %6s %6s %10s %10s %10s %10s %10s %8s" % (
        "theta", "#head", "#tail", "T-triv", "T-lam", "head_act", "head_triv", "Allowed", "判定")
    print(hdr)
    print("  " + "-" * 92)
    for th in (0.40, 0.45, 0.50, 0.525, 0.55, 0.5714, 0.60, 0.625, 0.65, 0.70, 1.00):
        cut = N ** th
        m = Qs <= cut
        nh = int(m.sum())
        tailE = E[~m]
        tailD2t = TRIV[~m].sum()
        tailE2 = (tailE * tailE).sum()
        if len(tailE) > 0 and (tailE > 0).any():
            lam = float((A[~m] / np.maximum(tailE, 1e-12)).max())
        else:
            lam = 1.0
        tailD2l = max(0.0, lam - 1.0) ** 2 * tailE2
        head_act = D2[m].sum()
        head_triv = TRIV[m].sum()
        ok_t = (tailD2t + head_act) <= Allowed
        ok_l = (tailD2l + head_act) <= Allowed
        mark = ("PASS" if ok_t else "FAIL") + "/" + ("PASS" if ok_l else "FAIL")
        print("  %-8.4f %6d %6d %10.4f %10.4f %10.4f %10.4f %10.4f   %s"
              % (th, nh, nQ - nh, tailD2t / nC, tailD2l / nC,
                 head_act / nC, head_triv / nC, Allowed / nC, mark))
    print()
    print("  列含义（全部除以 |C|）：")
    print("    T-triv  = 尾部单点可证上界的平方和（无条件，U 见文件头）")
    print("    T-lam   = 尾部 (lam-1)^2 * sumE^2，lam = 该尾部 max A_Q/E_Q（经验，非定理）")
    print("    head_act= 头部实测 sumD^2 ；head_triv = 头部单点界之和（对照，通常极大）")
    print("    判定    = (T-triv 方案 / T-lam 方案) 是否满足 头+尾 <= Allowed")
    print()
    print("  尾部 lam、max(A/E) 逐个 theta：")
    for th in (0.50, 0.55, 0.5714, 0.60, 0.625, 0.65):
        cut = N ** th
        m = Qs <= cut
        tE = E[~m]
        tA = A[~m]
        if len(tE) == 0:
            continue
        lam = float((tA / np.maximum(tE, 1e-12)).max())
        print("    theta=%-7.4f  #tail=%6d  max A/E=%.4f  (lam-1)^2=%.4f  T-lam/|C|=%.4f"
              % (th, len(tE), lam, (lam - 1.0) ** 2,
                 (lam - 1.0) ** 2 * (tE * tE).sum() / nC))


def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    N = 10 ** e
    d = setup(N)
    rows = measure(d)
    table(d, rows)


if __name__ == "__main__":
    main()
