# l2depth.py —— Γ 随「N-m 侧筛深度 Y」的累积曲线
#
# 关键问题：P-BR* 的涨落（Γ ≈ 0.68）到底由哪些素数产生？
# 把 "N-m 是素数" 放宽成 "N-m 是 Y-粗糙"，Y 从 50 一路升到 sqrt(N)（此时等价于素数），
# 看 Γ(Y) 的累积曲线：
#   - 若 Γ 在 Y 很小时就接近 0.68，则涨落由小素数主导（筛法可及的地盘）
#   - 若 Γ(Y) 缓慢爬升到 0.68，则每个素数区间贡献均匀（真正的素数分布问题）
#
# 注意每个 Y 都有自己的 |C| 与自己的主项（对照同一个量），所以曲线是干净的。
#
# 用法：python l2depth.py 8

import numpy as np
import sys
from math import isqrt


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


def measure(N, z, Y):
    """Y = None 表示素数侧（真实设定）；否则 N-m 只要求 Y-粗糙。"""
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    base = N - LO
    sp = primes_upto(isqrt(HI) + 1)

    C = np.ones(LEN, dtype=bool)
    # m 侧：z-粗糙
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    # N-m 侧
    if Y is None:
        plist = sp                       # 素数
    else:
        plist = sp[sp <= Y]              # Y-粗糙
    for p in plist:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False

    nC = int(C.sum())
    Nf = bigfac(N, z)
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1

    A, E = [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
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
            A.append(cnt)
            E.append(e)

    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)
    D = A - E
    sE = E.sum()
    sD2 = (D * D).sum()
    return nC, sE / nC, A.sum() / nC, sD2 / sE


def run(N, Ys):
    N = int(N)
    z = int(round(N ** 0.2))
    print("=" * 100)
    print("N=%.0e  z=%d" % (N, z))
    print("  %-14s %-11s %-11s %-11s %-10s %-9s"
          % ("Y (N-m 侧)", "|C|", "ΣE/|C|", "ΣA/|C|", "Γ(Y)", "ΔΓ"))
    prev = None
    rows = []
    for Y in Ys:
        nC, sEn, sAn, G = measure(N, z, Y)
        d = "" if prev is None else "%+.5f" % (G - prev)
        print("  %-14s %-11d %-11.6f %-11.6f %-10.5f %-9s"
              % (str(Y) if Y else "素数(真实)", nC, sEn, sAn, G, d))
        if prev is not None:
            rows.append((Y, G - prev))
        prev = G
    print()
    print("  各区间增量（ΔΓ）：")
    for Y, d in rows:
        print("    Y = %-8s  ΔΓ = %+.5f" % (str(Y), d))
    return


if __name__ == "__main__":
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    N = 10 ** e
    lim = int(isqrt(2 * N // 3)) + 2
    cand = [50, 100, 200, 400, 800, 1600, 3200, 6400, 12800, 25600, 51200]
    Ys = [y for y in cand if y < lim] + [None]
    run(N, Ys)
