# l2final.py —— 两种 CS 分解的渐近对决 + 正确主项下的最终余量
#
# 背景：P-BR 的 Cauchy–Schwarz 有两种拆法，渐近胜负完全不同。
#
#   (A) 全 Q 拆：  |sum_Q D_Q| <= sqrt(#Q * Gamma_full * M)
#       #Q ~ N^0.60, Gamma_full ~ const  =>  界/|C| ~ N^(-0.145)  ** 递减 **
#
#   (B) a-层拆：   |sum_Q D_Q| <= sqrt(#a * Gamma_A * M)
#       #a ~ N^0.30, Gamma_A ~ N^0.81    =>  界/|C| ~ N^(+0.11)   ** 递增 **
#
#   实测 Gamma_A 从 0.61 涨到 37.6（十年四个量级涨 60 倍），
#   而 Gamma_full 只从 0.58 涨到 0.77。
#   原因：#a 只有几百层，每层的偏差 S_a 是几百个 Q 的累积，
#   累积量本身有 ~N^0.8 的涨落；全 Q 拆把涨落摊回每个 Q，反而回到 Poisson 尺度。
#
#   => 正确的命题形式是全 Q 拆（即 P-BR 本身），a-层拆只是常数因子更优、渐近更差。
#
# 用法：python l2final.py 7 8 9 10

import numpy as np
import sys
from math import isqrt

I_CLOSED = 0.1823839212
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
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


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


def measure(N):
    N = int(N)
    z = int(round(N ** 0.2))
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Nf = bigfac(N, z)

    A, E, EZ, AA = [], [], [], []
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
            E.append(nC / float(Q))
            EZ.append(0.0 if zero else nC / float(Q))

    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)
    EZ = np.array(EZ, dtype=np.float64)
    M = float(E.sum())
    sumA = float(A.sum())
    D = A - E

    # (A) 全 Q 拆
    g_full = float((D ** 2).sum() / M)
    B_full = float(np.sqrt(len(A) * g_full * M))

    # (A') 全 Q 拆 + 归零主项（a|N 或 b|N 时该行恒为 0，是确定性事实）
    Mz = float(EZ.sum())
    Dz = A - EZ
    g_zero = float((Dz ** 2).sum() / Mz)
    B_zero = float(np.sqrt(len(A) * g_zero * Mz))

    # (B) a-层拆
    uq, inv = np.unique(AA, return_inverse=True)
    s = np.bincount(inv, weights=D, minlength=len(uq))
    g_A = float((s ** 2).sum() / M)
    B_A = float(np.sqrt(len(uq) * g_A * M))

    allow = TARGET * nC - M
    allow_z = TARGET * nC - Mz
    return dict(N=float(N), nC=nC, nQ=len(A), na=len(uq), M=M, sumA=sumA,
                g_full=g_full, B_full=B_full, g_A=g_A, B_A=B_A,
                rho_full=B_full / allow, rho_A=B_A / allow,
                Mz=Mz, g_zero=g_zero, B_zero=B_zero,
                rho_zero=B_zero / allow_z)


def table(res):
    print("=" * 100)
    print("  正确主项 M_Q = |C|/(ab) 下的两种拆法（全部实测）")
    print("  %-9s %-11s %-7s %-5s %-9s %-9s %-8s %-8s %-8s %-8s %-8s"
          % ("N", "|C|", "#Q", "#a", "M/|C|", "sumA/|C|", "G_full", "G_zero",
             "rho_f", "rho_A", "rho_z"))
    for d in res:
        print("  %-9.0e %-11d %-7d %-5d %-9.6f %-9.6f %-8.4f %-8.4f %-8.4f %-8.4f %-8.4f"
              % (d["N"], d["nC"], d["nQ"], d["na"], d["M"] / d["nC"],
                 d["sumA"] / d["nC"], d["g_full"], d["g_zero"],
                 d["rho_full"], d["rho_A"], d["rho_zero"]))
    print()
    print("  G_zero / rho_z：主项对 a|N、b|N 的行取 0（该行恒为 0，是确定性事实）。")
    print("  rho = 界 / (0.30|C| - M)；rho < 1 即 P3 <= 0.30 成立。")
    print()
    if len(res) >= 2:
        print("  标度指数")
        print("  %-20s %-10s %-10s %-10s %-10s %-10s"
              % ("区间", "|C|", "#Q", "G_full", "G_zero", "rho_z"))
        for i in range(1, len(res)):
            d0, d1 = res[i - 1], res[i]
            L = np.log(d1["N"] / d0["N"])
            def sl(f):
                a0, a1 = f(d0), f(d1)
                return np.log(a1 / a0) / L if a0 > 0 and a1 > 0 else float("nan")
            print("  %-20s %-10.3f %-10.3f %-10.3f %-10.3f %-10.3f"
                  % ("%.0e->%.0e" % (d0["N"], d1["N"]),
                     sl(lambda d: d["nC"]), sl(lambda d: d["nQ"]),
                     sl(lambda d: d["g_full"]), sl(lambda d: d["g_zero"]),
                     sl(lambda d: d["rho_zero"])))
        print()
        print("  判定：")
        print("    G_zero 在各尺度几乎不变（指数 ~0）  =>  命题是常数型，可当目标")
        print("    rho_z 指数 < 0                       =>  余量随 N 变宽")
        print("    a-层拆的 rho_A 指数 > 0              =>  该拆法渐近更差，不是正确形式")


if __name__ == "__main__":
    exps = [int(x) for x in (sys.argv[1:] or ["7", "8"])]
    res = []
    for e in exps:
        d = measure(10 ** e)
        print("N=%-11.0e |C|=%-10d #Q=%-6d #a=%-4d  G_full=%.4f  G_zero=%.4f  "
              "rho_f=%.4f  rho_z=%.4f"
              % (d["N"], d["nC"], d["nQ"], d["na"], d["g_full"], d["g_zero"],
                 d["rho_full"], d["rho_zero"]))
        res.append(d)
    print()
    table(res)
