# l2robust.py —— 稳健性：换 N 的素因子结构
#
# 动机：此前四个尺度 1e7..1e10 全都是 2^a·5^b 型，即 N 的素因子全部 <= z，
# 奇异级数处于最"通用"的位置。真正会改变结构的是 N 有素因子落在 (z, Y]：
#   z = N^0.2，Y = (2N/3)^(1/3) ~ N^(1/3)
# 若 a | N 则 N - abk = a(N/a - bk) 被 a 整除，而 p > N/3 >> a，
# 所以 p 不可能是 a，矛盾 => A_Q = 0，整行归零。
#
# 这是"确定性"的结构性偏差，与随机涨落无关，可能显著推高 Gamma。
# 本脚本在一个固定量级上比较不同素因子结构的 N。
#
# 用法：python l2robust.py 9        # 量级 10^9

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


def is_prime(n):
    n = int(n)
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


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


def measure(N, tag=""):
    N = int(N)
    z = int(round(N ** 0.2))
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())

    # N 的素因子分解
    fac = {}
    t = N
    p = 2
    while p * p <= t and p <= 10 ** 6:
        while t % p == 0:
            fac[p] = fac.get(p, 0) + 1
            t //= p
        p += 1 if p == 2 else 2
    if t > 1:
        fac[t] = fac.get(t, 0) + 1
    Nf = set(q for q in fac if q > z)          # 行归零的素因子
    mid = sorted(q for q in fac if z < q <= Y)  # 落在 (z, Y] 的

    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    A, E, EZ, AA, BB = [], [], [], [], []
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
            zero = (a in Nf) or (b in Nf)
            if zero:
                cnt = 0
            A.append(cnt)
            AA.append(a)
            BB.append(b)
            E.append(nC / float(Q))
            # 归零主项：a|N 或 b|N 时该行必为 0（确定性事实），主项也应为 0
            EZ.append(0.0 if zero else nC / float(Q))

    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)
    EZ = np.array(EZ, dtype=np.float64)
    D = A - E
    M = float(E.sum())
    sumA = float(A.sum())
    g_full = float((D ** 2).sum() / M)
    B_full = float(np.sqrt(len(A) * g_full * M))

    # 归零主项下的统计
    Mz = float(EZ.sum())
    Dz = A - EZ
    g_zero = float((Dz ** 2).sum() / Mz)
    B_zero = float(np.sqrt(len(A) * g_zero * Mz))

    allow = TARGET * nC - M
    allow_z = TARGET * nC - Mz
    rho = B_full / allow
    rho_z = B_zero / allow_z

    # 零行占比（a 或 b 被归零的 Q 数）
    AAa = np.array(AA)
    BBa = np.array(BB)
    if Nf:
        nzero_row = int(((np.isin(AAa, list(Nf))) | (np.isin(BBa, list(Nf)))).sum())
    else:
        nzero_row = 0

    print("  %-8s N=%-11d z=%-4d Y=%-5d |C|=%-9d #Q=%-6d #a=%-4d"
          % (tag, N, z, Y, nC, len(A), len(np.unique(AAa))))
    print("         N 分解 = %s ; 落在 (z,Y] 的因子 = %s ; 零行 Q 数 = %d (%.1f%%)"
          % ("*".join("%d^%d" % (q, fac[q]) if fac[q] > 1 else "%d" % q
                      for q in sorted(fac)), mid, nzero_row,
             100.0 * nzero_row / max(1, len(A))))
    print("         M/|C|=%.6f sumA/|C|=%.6f  G_full=%.4f  B/|C|=%.6f  rho=%.4f"
          % (M / nC, sumA / nC, g_full, B_full / nC, rho))
    print("         [归零主项] Mz/|C|=%.6f  G_zero=%.4f  Bz/|C|=%.6f  rho_z=%.4f"
          % (Mz / nC, g_zero, B_zero / nC, rho_z))
    return dict(N=N, tag=tag, nC=nC, nQ=len(A), na=len(np.unique(AAa)),
                M=M, sumA=sumA, g=g_full, B=B_full, rho=rho,
                Mz=Mz, gz=g_zero, Bz=B_zero, rhoz=rho_z,
                nzero=nzero_row, mid=mid)


def find_prime_near(x):
    x = int(x) | 1
    while not is_prime(x):
        x += 2
    return x


if __name__ == "__main__":
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    base = 10 ** e
    z = int(round(base ** 0.2))
    Y = int((2.0 * base / 3.0) ** (1.0 / 3.0)) + 1
    print("=" * 96)
    print("量级 10^%d：z=%d, Y=%d。比较不同素因子结构。" % (e, z, Y))
    print()

    cands = []

    # (1) 光滑：2^a * 5^b
    cands.append((base, "smooth"))

    # (2) 一个素因子落在 (z, Y]
    q1 = find_prime_near(0.35 * (z + Y))
    tgt = base // (2 * q1)
    p2 = find_prime_near(tgt)
    n = 2 * q1 * p2
    cands.append((n, "one-mid"))

    # (3) 两个素因子都在 (z, Y]
    qa = find_prime_near(0.3 * (z + Y))
    qb = find_prime_near(0.6 * (z + Y))
    tgt = base // (2 * qa * qb)
    p3 = find_prime_near(tgt)
    n = 2 * qa * qb * p3
    cands.append((n, "two-mid"))

    # (4) 三个素因子都在 (z, Y]（N = 2*q1*q2*q3，量级守住）
    qa = find_prime_near(0.55 * Y)
    qb = find_prime_near(0.75 * Y)
    tgt = base // (2 * qa * qb)
    qc = find_prime_near(min(tgt, 0.95 * Y))
    n = 2 * qa * qb * qc
    cands.append((n, "three-mid"))

    # (5) 两个大素因子（都 > Y，不该影响行）
    pA = find_prime_near(3 * base ** 0.5)
    pB = find_prime_near(base / (2.0 * pA))
    n = 2 * pA * pB
    cands.append((n, "two-big"))

    res = []
    for n, tag in cands:
        if n % 2:
            n += 1
        res.append(measure(n, tag))
        print()

    print("=" * 96)
    print("  %-10s %-11s %-6s %-9s %-9s %-9s %-10s %-8s %-9s %-9s"
          % ("结构", "N", "#Q", "M/|C|", "sumA/|C|", "G_full", "B/|C|", "rho",
             "G_zero", "rho_z"))
    for d in res:
        print("  %-10s %-11d %-6d %-9.6f %-9.6f %-9.4f %-10.6f %-8.4f %-9.4f %-9.4f"
              % (d["tag"], d["N"], d["nQ"], d["M"] / d["nC"],
                 d["sumA"] / d["nC"], d["g"], d["B"] / d["nC"], d["rho"],
                 d["gz"], d["rhoz"]))
    print()
    print("判据：若中间素因子的存在让 rho 暴涨到 1 以上，P-BR 的主项必须改成")
    print("      对 a|N、b|N 逐行归零的版本（那就不再是随机型命题）。")
    print("      归零版 rho_z 应当 <= 朴素版 rho（归零是确定性事实，不是拟合）。")
