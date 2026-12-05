# l2free2.py —— 双侧免费上界：θ 的真正下限在哪里？
#
# l2free.py 只用了"c 是 z-粗糙"这一个免费事实。
# 还可以无偿再加一条：m = N-p 既然是素数，那它当然也是 y-粗糙的（对任何 y）。
# 于是对任意 y：
#     A_Q <= #{ c in [N/(3Q), 2N/(3Q)] : c z-粗糙 且 N-Qc y-粗糙 }   =: F_Q(y)
# 这依然是严格的（F_Q(y) 就是某个超集的精确计数，不是筛法估计，无常数损失）。
# y -> sqrt(2N/3) 时 F_Q(y) = A_Q，退化为真值。
#
# 判据（给定分布水平 θ）：
#     Σ_{Q<=N^θ} E_Q  +  Σ_{Q>N^θ} F_Q(y)  <=  0.30·|C|
#
# 用法：python l2free2.py 8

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


def setup(N):
    N = int(N)
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    Nf = bigfac(N, z)
    # 真实 C
    C = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    for p in sp:
        p = int(p)
        st = (N - LO) % p
        if (N - LO) - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    nC = int(C.sum())
    # 模数集
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Qlist = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Qlist.append((a * b, a, b))
    return N, z, LO, HI, LEN, sp, Nf, C, nC, np.array([q[0] for q in Qlist]), Qlist


def counts_for(C, LO, LEN, Qs, Nf, Qlist, nC):
    """返回每个 Q 的 A_Q 与 E_Q（按 Qlist 顺序）。"""
    A = np.zeros(len(Qlist), dtype=np.float64)
    E = np.zeros(len(Qlist), dtype=np.float64)
    for i, (Q, a, b) in enumerate(Qlist):
        st = (-LO) % Q
        cnt = int(C[st::Q].sum()) if st < LEN else 0
        if (a in Nf) or (b in Nf):
            A[i] = 0.0
            E[i] = 0.0
        else:
            A[i] = cnt
            E[i] = nC / float(Q)
    return A, E


def build_roughC(N, z, LO, HI, LEN, sp, y):
    """m z-粗糙 且 N-m y-粗糙 的指示数组（y=None 表示 N-m 素数）。"""
    s = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            s[st::p] = False
    base = N - LO
    plist = sp if y is None else sp[sp <= y]
    for p in plist:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            s[st::p] = False
    return s


def run(N):
    (N, z, LO, HI, LEN, sp, Nf, C, nC, Qs, Qlist) = setup(N)
    A, E = counts_for(C, LO, LEN, Qs, Nf, Qlist, nC)
    print("=" * 116)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  ΣA/|C|=%.6f  ΣE/|C|=%.6f"
          % (N, z, nC, len(Qs), A.sum() / nC, E.sum() / nC))

    thetas = [0.45, 0.50, 0.525, 0.55, 0.575, 0.60, 0.625, 0.65]
    ys = [100, 300, 1000, 3000, 10000, 30000, 100000, 10 ** 9, None]

    # 先算每个 y 下的 F_Q
    tables = {}
    for y in ys:
        if y is not None and y >= isqrt(HI) + 1:
            y = None
        tag = "素数(真值)" if y is None else str(y)
        s = build_roughC(N, z, LO, HI, LEN, sp, y)
        F = np.zeros(len(Qlist), dtype=np.float64)
        for i, (Q, a, b) in enumerate(Qlist):
            st = (-LO) % Q
            cnt = int(s[st::Q].sum()) if st < LEN else 0
            if (a in Nf) or (b in Nf):
                cnt = 0
            F[i] = cnt
        tables[tag] = F

    # 检查：y=None 时应与 A 一致
    print("  自检：y=素数 的 F 与真实 A 的最大差 = %.1f"
          % np.abs(tables["素数(真值)"] - A).max())
    print()

    # 可行矩阵
    print("  可行矩阵（行=θ，列=y；单元格 = 合计/|C|，标 * 为可行）")
    hdr = "  %-8s %-9s" % ("theta", "ΣE(头)")
    for y in ys:
        tag = "素数" if (y is None or y >= isqrt(HI) + 1) else str(y)
        hdr += " %-9s" % ("y=" + tag)
    print(hdr)
    best = {}
    for th in thetas:
        X = N ** th
        h = Qs <= X
        sEh = E[h].sum() / nC
        line = "  %-8.3f %-9.4f" % (th, sEh)
        for y in ys:
            if y is not None and y >= isqrt(HI) + 1:
                y = None
            tag = "素数(真值)" if y is None else str(y)
            F = tables[tag]
            tot = sEh + F[~h].sum() / nC
            mark = "*" if tot <= TARGET else " "
            line += " %-8.4f%s" % (tot, mark)
            if tot <= TARGET:
                key = "素数(真值)" if y is None else str(y)
                if key not in best:
                    best[key] = th
        print(line)
    print()
    print("  各 y 下所需的最小 θ：")
    for k, v in best.items():
        print("    y = %-12s ⟹ θ_min ≈ %.3f" % (k, v))
    print()


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        run(10 ** e)
