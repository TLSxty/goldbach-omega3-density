# l2conc.py —— ΣE² 的能量集中在哪些 Q 上？P-BR* 的最难档在哪里
#
# P-BR*: Σ_Q D_Q² <= γ Σ_Q E_Q,  E_Q = |C|/Q (a|N 或 b|N 时取 0)
#
# 因为 ΣE²/ΣE 随 N 增长（实测 46.6 -> 109.6 -> 319.1，指数 0.37-0.46），
# 平方权重集中在小 Q。逐个 Q 档位看：
#   - 该档贡献 ΣE 的比例（= 主项预算）
#   - 该档贡献 ΣE² 的比例（= 平方权重）
#   - 该档实测 ΣD²/ΣE（该档的局部 Γ）
# 若某档局部 Γ >> 1，它就是 P-BR* 的瓶颈档。
#
# 用法：python l2conc.py 8 9

import numpy as np
import sys
from math import isqrt

TARGET = 0.30


def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def build_C(N, z):
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    C = np.ones(LEN, dtype=bool)
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    return C, LO, LEN


def bigfac(N, z):
    t = N
    out = set()
    for p in primes_upto(isqrt(N) + 1):
        p = int(p)
        while t % p == 0:
            t //= p
            if p > z:
                out.add(p)
    if t > 1:
        out.add(t)
    return out


def run(N, nbins=8):
    N = int(N)
    z = int(round(N ** 0.2))
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())
    Nf = bigfac(N, z)
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    Qs, A, E = [], [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            cnt = int(C[st::Q].sum()) if st < LEN else 0
            if (a in Nf) or (b in Nf):
                cnt = 0
                e = 0.0
            else:
                e = nC / float(Q)
            Qs.append(Q)
            A.append(cnt)
            E.append(e)

    Qs = np.array(Qs, dtype=np.float64)
    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)
    D = A - E
    sE = E.sum()
    sE2 = (E * E).sum()
    sD2 = (D * D).sum()
    print("=" * 100)
    print("N=%-11d z=%-5d |C|=%-10d #Q=%-7d  总体 Γ=%.4f  ΣE²/ΣE=%.2f"
          % (N, z, nC, len(A), sD2 / sE, sE2 / sE))

    # 按 Q 的对数分档
    lq = np.log10(Qs)
    lo, hi = lq.min(), lq.max()
    edges = np.linspace(lo, hi, nbins + 1)
    print("  %-13s %-8s %-10s %-10s %-10s %-11s %-10s"
          % ("log10(Q) 档", "#Q", "ΣE占比", "ΣE²占比", "ΣD²占比", "局部Γ", "该档E_Q均值"))
    for i in range(nbins):
        m = (lq >= edges[i]) & (lq <= edges[i + 1] if i == nbins - 1 else lq < edges[i + 1])
        if not m.any():
            continue
        e, d2, e2 = E[m].sum(), (D[m] ** 2).sum(), (E[m] ** 2).sum()
        print("  %-13s %-8d %-10.4f %-10.4f %-10.4f %-11.4f %-10.1f"
              % ("%.2f-%.2f" % (edges[i], edges[i + 1]), int(m.sum()),
                 e / sE, e2 / sE2, d2 / sD2, d2 / e if e > 0 else float("nan"),
                 E[m].mean()))

    # 累计：最小的那批 Q 贡献多少平方权重
    order = np.argsort(Qs)
    Es = E[order]
    D2s = (D[order] ** 2)
    cumE2 = np.cumsum(Es ** 2) / sE2
    cumD2 = np.cumsum(D2s) / sD2
    print()
    print("  按 Q 从小到大累计：")
    for frac in (0.05, 0.10, 0.25, 0.50):
        k = int(frac * len(Qs)) - 1
        if k < 0:
            continue
        print("    最小 %3d%% 的 Q（Q <= %.3e）：占 ΣE² 的 %5.1f%%，占 ΣD² 的 %5.1f%%"
              % (int(frac * 100), Qs[order][k], 100 * cumE2[k], 100 * cumD2[k]))
    print()
    # 归一化偏差的分布：z_Q = D_Q / sqrt(E_Q)
    mask = E > 1.0
    zq = D[mask] / np.sqrt(E[mask])
    print("  归一化偏差 z_Q = D_Q/√E_Q（只取 E_Q > 1 的 %d 个 Q）: 均值 %.4f  std %.4f  "
          "|z|>2 的占比 %.3f%%  |z|>3 的占比 %.3f%%"
          % (mask.sum(), zq.mean(), zq.std(),
             100 * (np.abs(zq) > 2).mean(), 100 * (np.abs(zq) > 3).mean()))
    print("  （正态参照：|z|>2 应 4.55%%，|z|>3 应 0.27%%）")
    print()
    return dict(N=N, nC=nC, G=sD2 / sE, sE2=sE2 / sE)


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8", "9"])]:
        run(10 ** e)
