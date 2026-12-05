# l2surv.py —— 跨尺度 + 多结构的联合检验：G_zero 是否真的是常数型
#
# 核心问题：归零主项后 G_zero = sum_Q (A_Q - Ezero_Q)^2 / Mz 在各尺度是否接近常数。
# 若接近，则 rho_z ~ G_zero^{1/2} * sqrt(#Q * Mz) / allow ~ N^(0.745-0.89) = N^-0.145
# 即 rho_z 单调递减，P3 <= 0.30 对充分大 N 成立。
#
# 用法：python l2surv.py 7 8 9 10
# 每个尺度跑 1 个光滑 + 3 个不同数目中间素因子的 N。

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


def find_prime_near(x):
    x = int(x) | 1
    while not is_prime(x):
        x += 2
    return x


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


def factor(N):
    fac = {}
    t = N
    p = 2
    while p * p <= t and p <= 10 ** 7:
        while t % p == 0:
            fac[p] = fac.get(p, 0) + 1
            t //= p
        p += 1 if p == 2 else 2
    if t > 1:
        fac[t] = fac.get(t, 0) + 1
    return fac


def measure(N, tag=""):
    N = int(N)
    z = int(round(N ** 0.2))
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())
    fac = factor(N)
    Nf = set(q for q in fac if q > z)
    mid = sorted(q for q in fac if z < q <= Y)

    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    A, EZ, AA = [], [], []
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
            EZ.append(0.0 if zero else nC / float(Q))

    A = np.array(A, dtype=np.float64)
    EZ = np.array(EZ, dtype=np.float64)
    Mz = float(EZ.sum())
    Dz = A - EZ
    g = float((Dz ** 2).sum() / Mz)
    B = float(np.sqrt(len(A) * g * Mz))
    allow = TARGET * nC - Mz
    rho = B / allow
    # Poisson 基准：若 D_Q 独立同 E_Q 方差，则 G 应为 sumE/M = 1（用非归零主项时）
    poisson = 1.0
    print("  %-8s N=%-11d |C|=%-9d #Q=%-6d #a=%-4d mid=%-2d  "
          "Mz/|C|=%.6f  G=%.4f  rho=%.4f"
          % (tag, N, nC, len(A), len(np.unique(AA)), len(mid),
             Mz / nC, g, rho))
    return dict(N=float(N), tag=tag, nC=nC, nQ=len(A), na=len(np.unique(AA)),
                g=g, rho=rho, Mz=Mz, nzero=len(Nf), mid=mid)


def make_N(e, nmid, seed=0):
    """构造 10^e 量级、恰有 nmid 个素因子落在 (z, Y] 的偶数 N。"""
    base = 10 ** e
    z = int(round(base ** 0.2))
    Y = int((2.0 * base / 3.0) ** (1.0 / 3.0)) + 1
    if nmid == 0:
        return base
    rng = np.random.default_rng(seed)
    qs = []
    prod = 2
    for i in range(nmid):
        # 在 (z, Y] 里均匀取一个素数，避开已用的
        for _ in range(200):
            x = z + 1 + int(rng.random() * max(1, Y - z - 1))
            q = find_prime_near(x)
            if q <= Y and q not in qs:
                break
        else:
            q = find_prime_near(z + 3 + 7 * i)
        qs.append(q)
        prod *= q
    rest = base // prod
    if rest < 4:
        return None
    p = find_prime_near(rest)
    n = prod * p
    while n % 2:
        p += 2
        while not is_prime(p):
            p += 2
        n = prod * p
    return n


if __name__ == "__main__":
    exps = [int(x) for x in (sys.argv[1:] or ["8"])]
    allres = []
    for e in exps:
        print("=" * 100)
        print("量级 10^%d" % e)
        for nmid in (0, 1, 2):
            n = make_N(e, nmid, seed=e + nmid)
            if n is None:
                continue
            try:
                allres.append(measure(n, "mid%d" % nmid))
            except Exception as ex:
                print("  跳过（%s）" % ex)
        print()

    print("=" * 100)
    print("  %-9s %-8s %-11s %-6s %-8s %-8s %-8s"
          % ("量级", "结构", "N", "#Q", "Mz/|C|", "G_zero", "rho_z"))
    for d in allres:
        print("  %-9.0e %-8s %-11d %-6d %-8.6f %-8.4f %-8.4f"
              % (d["N"], d["tag"], d["N"], d["nQ"], d["Mz"] / d["nC"],
                 d["g"], d["rho"]))
    print()
    gs = [d["g"] for d in allres]
    rs = [d["rho"] for d in allres]
    print("G_zero: 范围 %.4f – %.4f，中位 %.4f，均值 %.4f"
          % (min(gs), max(gs), float(np.median(gs)), float(np.mean(gs))))
    print("rho_z : 范围 %.4f – %.4f" % (min(rs), max(rs)))
    print()
    print("判据：G_zero 全部 < 1 且无明显上升趋势 => P-BR(1) 数值成立，命题可当目标。")
