# l2tail.py —— 诊断：免费界为什么"数值好但证不出"
#
# 对每个 Q 同时给出三个量：
#   A_Q      精确真值                （只用于对照）
#   F_Q(u)   精确免费计数，u = sqrt(X_Q)  （真值意义上的上界）
#   X_Q      平凡上界
# 以及可证筛深 u_Q = sqrt(X_Q)（区间型序列的 Selberg 层上限）。
#
# 关键看点：u_Q < z 的那些 Q，"免费界"退化回 X_Q，而它们的 X_Q 之和很大。
#
# 用法：python l2tail.py 8

import numpy as np
import sys
from math import log, sqrt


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


def build(N):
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
    Qs = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            Qs.append(a * int(b))
    return dict(N=N, z=z, LO=LO, HI=HI, Cm=Cm, nC=nC,
                Qs=np.array(sorted(set(Qs)), dtype=np.int64))


def exact_A(d):
    LO, Cm, Qs = d['LO'], d['Cm'], d['Qs']
    out = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q); c1 = (LO + Q - 1) // Q; c2 = d['HI'] // Q
        if c2 < c1: continue
        out[i] = int(Cm[Q * c1 - LO::Q].sum())
    return out


def exact_F(d, u_cap):
    """F_Q(u_Q), u_Q = min(u_cap, sqrt(X_Q))，c 与 N-Qc 双侧 z-粗糙"""
    N, LO, HI, z, Qs = d['N'], d['LO'], d['HI'], d['z'], d['Qs']
    pz = primes_upto(z)
    out = np.zeros(len(Qs), dtype=np.int64)
    us = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q); c1 = (LO + Q - 1) // Q; c2 = HI // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        u = int(min(u_cap, sqrt(X)))
        us[i] = u
        ok = np.ones(X, dtype=bool)
        # c 侧：全部 p<=z
        for p in pz:
            p = int(p); st = (-c1) % p
            if st < X: ok[st::p] = False
        # N-Qc 侧：p<=z 中 p∤Q 的（p|N 时该类已被 c≡0 覆盖）
        for p in pz:
            p = int(p)
            if Q % p == 0: continue
            if N % p == 0: continue
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
        # 再向 z<p<=u 推
        if u > z:
            for p in primes_upto(u):
                p = int(p)
                if p <= z: continue
                if Q % p == 0: continue
                r = (N % p) * pow(Q % p, p - 2, p) % p
                st = (r - c1) % p
                if st < X: ok[st::p] = False
        out[i] = int(ok.sum())
    return out, us


def run(N):
    d = build(N)
    N, z, nC, Qs = d['N'], d['z'], d['nC'], d['Qs']
    LO, HI = d['LO'], d['HI']
    Qmax = int(Qs.max())
    X = np.array([(HI // int(q)) - ((LO - 1) // int(q)) for q in Qs], dtype=float)
    A = exact_A(d)
    F, U = exact_F(d, 10 ** 9)

    print("=" * 112)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^{%.4f}"
          % (N, z, nC, len(Qs), Qmax, log(Qmax) / log(N)))
    print("  SumX/|C|=%.3f  SumA/|C|=%.6f  SumF(u_Q)/|C|=%.4f"
          % (X.sum() / nC, A.sum() / nC, F.sum() / nC))
    print("  u_Q 范围: %d .. %d   (z=%d)" % (U.min(), U.max(), z))
    print("  u_Q < z 的 Q 个数: %d / %d  它们的 SumX/|C| = %.3f"
          % (int((U < z).sum()), len(Qs), X[U < z].sum() / nC))
    print()
    print("  %-9s %-7s %-11s %-11s %-11s %-11s"
          % ("theta", "#Q尾", "SumX/|C|", "SumA/|C|", "SumF/|C|", "u_min..max"))
    for theta in [0.50, 0.55, 0.575, 0.60, 0.625, 0.65]:
        cut = N ** theta
        m = Qs > cut
        print("  %-9.3f %-7d %-11.4f %-11.6f %-11.6f %d..%d"
              % (theta, int(m.sum()), X[m].sum() / nC, A[m].sum() / nC,
                 F[m].sum() / nC, U[m].min() if m.any() else 0, U[m].max() if m.any() else 0))
    print()
    print("  说明：SumX 是平凡上界，SumF 是真值意义的上界，SumA 是真值。")
    print("        若 SumX >> 0.30 而 SumF << 0.30，说明该尾段全靠 X_Q 很小、")
    print("        而 u_Q < z 使得筛法根本无法作用 —— 数值便宜，证明拿不到。")
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
