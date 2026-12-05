# l2disp.py —— P-BR* 的能量结构：证明它需要跨过什么
#
# P-BR*: Σ_Q (A_Q - E_Q^zero)^2 <= γ Σ_Q E_Q^zero ,  γ = O(1)
# 实测 Γ_zero ≈ 0.68（常数）。
#
# 但 ΣD² 是"差值"，它的规模由 ΣE² 决定，而 ΣE² >> ΣE。
# 因此 P-BR* 等价于一个极其精确的"同步"陈述：
#     Σ_Q A_Q²  必须与  Σ_Q E_Q² + 2Σ_Q D_Q E_Q  吻合到相对精度 ~sqrt(ΣE/ΣE²)
# 本脚本量化这个精度要求，并给出任何证明必须跨过的门槛。
#
# 分解（三个恒等式，全部可数值校验）：
#   Σ_Q A_Q² = Diag + Off ,  Diag = Σ_Q A_Q  (m=m' 项)
#   Off 是按 gcd 耦合的"离对角"部分
#   Σ_Q D_Q² = Σ_Q A_Q² - 2Σ_Q A_Q E_Q + Σ_Q E_Q²
#
# 用法：python l2disp.py 8 9 10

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


def run(N):
    N = int(N)
    z = int(round(N ** 0.2))
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())
    Nf = bigfac(N, z)
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    A, E = [], []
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
                E.append(0.0)
            else:
                E.append(nC / float(Q))
            A.append(cnt)

    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)
    D = A - E

    sA = float(A.sum())
    sE = float(E.sum())
    sA2 = float((A * A).sum())
    sE2 = float((E * E).sum())
    sAE = float((A * E).sum())
    sD2 = float((D * D).sum())
    sDabs = float(np.abs(D).sum())

    # 恒等式校验
    chk = sA2 - 2 * sAE + sE2 - sD2

    # P-BR* 的目标与实测
    allow_y = sE * 1e9          # γ = O(1) 的"常数"含义：以 1 为参照
    # 需要的"同步精度"：ΣA² 必须与 ΣE²+2ΣDE 吻合到的相对精度
    sync_tol = np.sqrt(sD2 / sE2) if sE2 > 0 else float("nan")

    print("N=%-12d z=%-5d |C|=%-10d #Q=%-7d" % (N, z, nC, len(A)))
    print("  ΣA/|C|   = %.6f      ΣE/|C|   = %.6f      Σ(A-E)/|C| = %+.6f"
          % (sA / nC, sE / nC, (sA - sE) / nC))
    print("  ΣA²/|C|² = %.6f      ΣE²/|C|² = %.6f      ΣAE/|C|²  = %.6f"
          % (sA2 / nC ** 2, sE2 / nC ** 2, sAE / nC ** 2))
    print("  ΣE²/ΣE  = %.4f      ΣE²/|C| = %.4f   (E² 被小 Q 主导的程度)"
          % (sE2 / sE, sE2 / nC))
    print("  Γ = ΣD²/ΣE = %.5f    Σ|D|/|C| = %.6f   ΣD²/ΣE² = %.6f"
          % (sD2 / sE, sDabs / nC, sD2 / sE2))
    print("  恒等式校验 (ΣA²-2ΣAE+ΣE²-ΣD²) = %.3e  (应为 0)" % chk)
    print("  同步精度要求 sqrt(ΣD²/ΣE²) = %.6f  ->  ΣA² 与 ΣE² 必须吻合到 %.4f%%"
          % (sync_tol, 100 * sync_tol))
    print("  等价地说：误差项必须比主项小 %.1f 倍（1/√比值）"
          % (1.0 / sync_tol if sync_tol > 0 else float("inf")))
    print()
    return dict(N=N, nC=nC, nQ=len(A), sA=sA, sE=sE, sA2=sA2, sE2=sE2,
                sAE=sAE, sD2=sD2, sDabs=sDabs, G=sD2 / sE, sync=sync_tol)


if __name__ == "__main__":
    exps = [int(x) for x in (sys.argv[1:] or ["8", "9"])]
    res = [run(10 ** e) for e in exps]
    print("=" * 96)
    print("  %-10s %-11s %-9s %-9s %-9s %-9s %-8s %-9s"
          % ("N", "|C|", "ΣA/|C|", "ΣE/|C|", "Γ", "σ(E²)/|C|", "同步精度", "标度"))
    for d in res:
        print("  %-10.0e %-11d %-9.6f %-9.6f %-9.5f %-9.2f %-8.5f"
              % (d["N"], d["nC"], d["sA"] / d["nC"], d["sE"] / d["nC"],
                 d["G"], d["sE2"] / d["nC"], d["sync"]))
    if len(res) >= 2:
        print()
        print("  逐段标度指数：")
        for i in range(1, len(res)):
            d0, d1 = res[i - 1], res[i]
            L = np.log(d1["N"] / d0["N"])
            def sl(f):
                v0, v1 = f(d0), f(d1)
                return np.log(v1 / v0) / L if v0 > 0 and v1 > 0 else float("nan")
            print("    %.0e->%.0e : ΣA² %.3f   ΣE² %.3f   ΣE²/ΣE %.3f   Γ %.3f"
                  % (d0["N"], d1["N"], sl(lambda d: d["sA2"]),
                     sl(lambda d: d["sE2"]), sl(lambda d: d["sE2"] / d["sE"]),
                     sl(lambda d: d["G"])))
    print()
    print("解读：")
    print("  ΣE²/|C| 若随 N 增长（指数 > 0），说明 E² 的权重集中在小 Q，")
    print("  那些 Q 上的单个相对误差要求 ~1/sqrt(E_Q)，最严的一档是 Q ~ z²。")
    print("  任何基于『逐点筛法上界』的证明都不够（需要 ΣE² 量级的抵消），")
    print("  必须有跨 Q 的实质性抵消 —— 这正是 dispersion / 第二矩方法的地盘。")
