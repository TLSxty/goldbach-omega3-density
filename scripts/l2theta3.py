# -*- coding: utf-8 -*-
r"""
l2theta3.py —— 把"逐 Q 最坏情形 T_Q"换成"分带 CS"，反解 theta*

【改进点（关键）】
l2theta.py 用的是逐 Q 最坏情形 T_Q = max(E_Q^2, (U_Q-E_Q)^2)，对每个 Q 都取最坏，
非常浪费。正确做法是用恒等式 + 分带 Cauchy-Schwarz：

    sum_tail D^2 = sum_tail A^2 - 2*sum_tail A*E + sum_tail E^2
    sum_tail A^2 <= sum_band (max_{Q in band} U_Q) * (sum_{band} A_Q)      （纯初等）

于是
    sum_tail D^2 <= BAND_tail - 2*AE_tail + E2_tail

判据：
    headD2 + BAND_tail - 2*AE_tail + E2_tail <= Allowed

其中 headD2 用实测（代表"头部已被某个第二矩定理控住"），tail 全用可证量。
反解 theta*。

用法：python l2theta3.py 7 8 9 [nb]
"""
import sys
import numpy as np


def sieve_bool(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def build(N, K=1.0):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool); rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
    spi = np.cumsum(isp)

    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    As, Bs = [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        for b in pp[(pp >= a) & (pp <= int((2 * N / (3 * int(a))) ** 0.5))]:
            As.append(int(a)); Bs.append(int(b))
    As = np.array(As, np.int64); Bs = np.array(Bs, np.int64)
    Qs = As * Bs
    pl = primes_upto(max(z, 200000))

    def pi_cnt(x):
        return 0 if x < 2 else int(spi[min(int(x), len(spi) - 1)])

    def G(gl):
        tot = 0.0; m = len(gl); st = [(0, 1.0)]
        while st:
            i, g = st.pop()
            tot += g
            for j in range(i, m):
                st.append((j + 1, g * gl[j][1]))
        return tot

    A = np.zeros(len(Qs)); U = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        Q = int(Q)
        c1 = (LO + Q - 1) // Q; c2 = (2 * N // 3) // Q
        X = c2 - c1 + 1
        A[i] = int(Cm[(-LO) % Q::Q].sum())
        Dc = max(2, int(np.sqrt(X))); u = min(Dc, z)
        if X < z * z:
            gl = [(int(p), 1.0 / (int(p) - 1)) for p in pl if p <= u and Q % int(p)]
            base = max(1.0, pi_cnt(c2) - pi_cnt(c1 - 1)) / G(gl)
        else:
            gl = []
            for p in pl:
                p = int(p)
                if p > u:
                    break
                if p <= z:
                    rho = 2 if (N % p and Q % p) else 1
                else:
                    rho = 0 if Q % p == 0 else 1
                if rho:
                    gl.append((p, rho / (p - rho)))
            base = X / G(gl)
        U[i] = base + K * Dc
    E = nC / Qs.astype(float)
    D = A - E
    Allowed = (0.30 * nC - E.sum()) ** 2 / len(Qs)
    return dict(N=N, nC=nC, Qs=Qs, A=A, E=E, D=D, U=U, Allowed=Allowed, z=z, K=K)


def band_bound(Qtmp, Utmp, Atmp, nb):
    if len(Qtmp) == 0:
        return 0.0
    lo, hi = np.log10(Qtmp.min()), np.log10(Qtmp.max())
    if hi - lo < 1e-9:
        return Utmp.max() * Atmp.sum()
    edges = np.linspace(lo, hi, nb + 1)
    tot = 0.0
    for k in range(nb):
        m = (np.log10(Qtmp) >= edges[k]) & (np.log10(Qtmp) < edges[k + 1])
        if m.any():
            tot += Utmp[m].max() * Atmp[m].sum()
    return tot


def run(N, nb=32, K=1.0):
    d = build(N, K)
    nC, Qs, A, E, D, U, Allowed = d["nC"], d["Qs"], d["A"], d["E"], d["D"], d["U"], d["Allowed"]
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| K=%.2f nb=%d ====="
          % (N, nC, len(Qs), Allowed / nC, K, nb))
    print("sumD2/|C|=%.6f (实测参照)  违反U<A=%d" % ((D * D).sum() / nC, int((U < A).sum())))
    print("%-8s %-7s %-12s %-12s %-12s %-9s %-8s"
          % ("theta", "#tail", "headD2/|C|", "BANDtail/|C|", "合计/|C|", "比值", "判定"))
    best = None
    for th in (0.400, 0.450, 0.500, 0.525, 0.550, 0.575, 0.600, 0.610,
               0.620, 0.625, 0.630, 0.650):
        head = Qs <= N ** th
        h = float((D[head] ** 2).sum())
        t = band_bound(Qs[~head], U[~head], A[~head], nb)
        aet = float((A[~head] * E[~head]).sum()); e2t = float((E[~head] ** 2).sum())
        tot = h + t - 2 * aet + e2t
        ok = tot <= Allowed
        if ok and best is None:
            best = th
        print("%-8.3f %-7d %-12.6f %-12.4f %-12.4f %-9.4f %-8s"
              % (th, int((~head).sum()), h / nC, t / nC, tot / nC, tot / Allowed,
                 "PASS" if ok else "FAIL"))
    print(">>> theta* = %s" % (best if best else ">0.65"))
    print(">>> 文献：BV 0.500 / BFI 0.5714 / Maynard 0.600 / Pascadi 0.6168 / LP 0.625")
    return best


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if args and args[-1].isdigit() and len(args) > 1 else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
