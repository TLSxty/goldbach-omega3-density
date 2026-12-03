# l2level.py —— 需要多大的"分布水平"？把已知工具线画在同一张图上
#
# 已知的无条件分布水平（对素数 AP 的均方/双线性型）：
#   BV  (Bombieri-Vinogradov)      theta = 1/2   = 0.500
#   BFI (Bombieri-Friedlander-Iwaniec, well-factorable) theta = 4/7 = 0.5714
#   Maynard 2020 (triply well-factorable)               theta = 3/5 = 0.600
#   Pascadi 2025 (光滑数)                                theta = 66/107 = 0.6168
#   Pascadi 2025b (素数+光滑数, 去掉 Selberg 特征值猜想)    theta = 5/8 = 0.625
#
# 本脚本量出：ΣE 与 ΣD² 在 Q <= N^theta 内各占多少。
# 判据：若要"用 theta 水平的结果控制前缀、其余用平凡界"，需要前缀覆盖足够多的主项。
#
# 用法：python l2level.py 8 9

import numpy as np
import sys
from math import isqrt

LEVELS = [("BV", 0.5), ("BFI", 4 / 7), ("Maynard", 0.6),
          ("Pascadi-smooth", 66 / 107), ("Pascadi-5/8", 0.625),
          ("(假设) 2/3", 2 / 3), ("(假设) 0.7", 0.7)]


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


def collect(N):
    N = int(N)
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    base = N - LO
    sp = primes_upto(isqrt(HI) + 1)
    C = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    nC = int(C.sum())
    Nf = bigfac(N, z)
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Qs, A, E = [], [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Qq = a * b
            st = (-LO) % Qq
            cnt = int(C[st::Qq].sum()) if st < LEN else 0
            if (a in Nf) or (b in Nf):
                cnt = 0
                e = 0.0
            else:
                e = nC / float(Qq)
            Qs.append(Qq)
            A.append(cnt)
            E.append(e)
    return (nC, np.array(Qs, float), np.array(A, float), np.array(E, float),
            int(max(Qs)))


def run(N):
    nC, Q, A, E, Qmax = collect(N)
    D = A - E
    sE = E.sum()
    sA = A.sum()
    sD2 = (D * D).sum()
    sD = D.sum()
    print("=" * 112)
    print("N=%.0e  |C|=%d  #Q=%d  Qmax=%d=N^{%.3f}  ΣE/|C|=%.6f  ΣA/|C|=%.6f  Γ=%.4f"
          % (N, nC, len(Q), Qmax, np.log10(Qmax) / np.log10(N),
             sE / nC, sA / nC, sD2 / sE))
    print()
    print("  %-16s %-8s %-9s %-10s %-10s %-10s %-11s"
          % ("水平 theta", "N^theta", "#Q", "ΣE占比", "ΣA占比", "ΣD²占比", "前缀内Γ"))
    for name, th in LEVELS:
        X = N ** th
        m = Q <= X
        if not m.any():
            print("  %-16s %-8.3e %-9s %s" % (name, X, 0, "无"))
            continue
        print("  %-16s %-8.3e %-9d %-10.4f %-10.4f %-10.4f %-11.4f"
              % (name, X, int(m.sum()), E[m].sum() / sE, A[m].sum() / sA,
                 (D[m] ** 2).sum() / sD2,
                 (D[m] ** 2).sum() / E[m].sum() if E[m].sum() > 0 else 0))
    print()
    # 反解：要让前缀覆盖 90%/95%/99% 的主项，theta 需要多大
    print("  反解所需水平（按 ΣE 覆盖率）：")
    o = np.argsort(Q)
    cumE = np.cumsum(E[o]) / sE
    for frac in (0.50, 0.70, 0.90, 0.95, 0.99):
        k = int(np.searchsorted(cumE, frac))
        if k >= len(Q):
            k = len(Q) - 1
        Qk = Q[o][k]
        print("    覆盖 %2d%% 主项需 Q 到 %.3e  ⟹ theta = %.4f"
              % (int(frac * 100), Qk, np.log10(Qk) / np.log10(N)))
    print()
    print("  预算视角：ΣE/|C| = %.6f，门槛 0.30 ⟹ 允许的 ΣD = %+.6f|C|（主项的 %.1f%%）"
          % (sE / nC, 0.30 - sE / nC, 100 * (0.30 - sE / nC) / (sE / nC)))
    print("  实测 ΣD/|C| = %+.6f ；Σ|D|/|C| = %.6f" % (sD / nC, np.abs(D).sum() / nC))
    print()
    return


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8", "9"])]:
        run(10 ** e)
