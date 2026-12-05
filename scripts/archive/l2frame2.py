# l2frame2.py —— a-层（与 b-层）色散形式的 L² Selberg–Bombieri，含阈值与标度
#
# 动机：
#   普通 CS 把 #Q 个偏差直接平方求和，得到  sum|D| <= sqrt(#Q * sum D^2)。
#   但 D_ab 天然按 a 分层。若先在 b 方向求和（层内允许抵消），再用 CS：
#       sum_Q D = sum_a (sum_b D_ab)
#       |sum_Q D| <= sqrt(#a) * sqrt( sum_a (sum_b D_ab)^2 ) = sqrt(#a * Disp)
#   #a << #Q，所以同样的 Disp 能换来更紧的界。这就是「a-层色散」。
#
# 记：DispA = sum_a (sum_b D_ab)^2,  DispB = sum_b (sum_a D_ab)^2
#     GammaA = DispA / sum E,        GammaB = DispB / sum E
#   充分条件：GammaA <= GammaA_max := (0.117616)^2 * |C| / (#a * sumE/|C|) ... 见下

import numpy as np
import sys
from math import isqrt


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return np.nonzero(s)[0].astype(np.int64)


def build(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    Cm = np.ones(LEN, dtype=bool)
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            Cm[st::p] = False
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            Cm[st::p] = False
    return Cm, LO, HI, z


def qlist(N, z):
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    aa = pp[(pp > z) & (pp <= Y)]
    out = []
    for a in aa:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        lo = int(np.searchsorted(pp, a))
        hi = int(np.searchsorted(pp, Bm, side='right'))
        for b in pp[lo:hi]:
            out.append((a, int(b), a * int(b)))
    return out


def phiQ(a, b):
    return float(a * (a - 1)) if a == b else float((a - 1) * (b - 1))


def run(N):
    Cm, LO, HI, z = build(N)
    nC = int(Cm.sum())
    qs = qlist(N, z)
    print("N=%d  z=%d  |C_N|=%d  #Q=%d" % (N, z, nC, len(qs)))

    da = {}      # a -> [sumD, sumD2, nb]
    db = {}      # b -> [sumD, sumD2, na]
    sE = sD = sD2 = sDab = 0.0
    for (a, b, Q) in qs:
        st = (-LO) % Q
        A = int(Cm[st::Q].sum()) if st < Cm.shape[0] else 0
        E = nC / phiQ(a, b)
        D = A - E
        sE += E; sD += D; sD2 += D * D; sDab += abs(D)
        ra = da.get(a)
        if ra is None:
            da[a] = [D, D * D, 1]
        else:
            ra[0] += D; ra[1] += D * D; ra[2] += 1
        rb = db.get(b)
        if rb is None:
            db[b] = [D, D * D, 1]
        else:
            rb[0] += D; rb[1] += D * D; rb[2] += 1

    na, nb = len(da), len(db)
    DispA = sum(v[0] * v[0] for v in da.values())
    DispB = sum(v[0] * v[0] for v in db.values())
    gA = DispA / sE
    gB = DispB / sE

    I = 0.1823839212
    allow = 0.30 - I
    # 普通 CS
    cs = (len(qs) * sD2) ** 0.5 / nC
    # a-层 & b-层
    ba = (na * DispA) ** 0.5 / nC
    bb = (nb * DispB) ** 0.5 / nC
    # 阈值：sqrt(n * Gamma * sE) <= allow * |C|
    gAmax = (allow ** 2) * nC * nC / (na * sE)
    gBmax = (allow ** 2) * nC * nC / (nb * sE)

    print("  #a = %d   #b = %d   (平均每 a 有 %.2f 个 b)" % (na, nb, len(qs) / float(na)))
    print("  sumA/|C| = %.6f   sumE/|C| = %.6f   sumD/|C| = %.6f   sum|D|/|C| = %.6f"
          % ((sE + sD) / nC, sE / nC, sD / nC, sDab / nC))
    print("  sumD^2 = %.2f" % sD2)
    print()
    print("  %-16s %14s %10s %12s %10s"
          % ("", "dispersion", "Gamma", "Gamma_max", "余量"))
    print("  %-16s %14.2f %10.4f %12.4f %9.1fx" % ("全 Q（普通 CS）", sD2, sD2 / sE,
                                                  (allow ** 2) * nC * nC / ((len(qs)) * sE),
                                                  ((allow ** 2) * nC * nC / (len(qs) * sE)) / (sD2 / sE)))
    print("  %-16s %14.2f %10.4f %12.4f %9.1fx" % ("a-层", DispA, gA, gAmax, gAmax / gA))
    print("  %-16s %14.2f %10.4f %12.4f %9.1fx" % ("b-层", DispB, gB, gBmax, gBmax / gB))
    print()
    print("  界的形式为 sqrt(#x * Disp_x)/|C|，其中 x = a 或 b：")
    print("    普通 CS   : %.6f    (占允许 %.1f%%)" % (cs, 100 * cs / allow))
    print("    a-层      : %.6f    (占允许 %.1f%%)" % (ba, 100 * ba / allow))
    print("    b-层      : %.6f    (占允许 %.1f%%)" % (bb, 100 * bb / allow))
    print("    允许      : %.6f" % allow)
    print()
    # 层内偏差的符号结构
    negA = sum(1 for v in da.values() if v[0] < 0)
    negB = sum(1 for v in db.values() if v[0] < 0)
    print("  层内和为负的比例： a-层 %d/%d (%.1f%%)   b-层 %d/%d (%.1f%%)"
          % (negA, na, 100.0 * negA / na, negB, nb, 100.0 * negB / nb))
    szA = sum(abs(v[0]) for v in da.values()) / nC
    szB = sum(abs(v[0]) for v in db.values()) / nC
    print("  sum_a |sum_b D| / |C| = %.6f   (<= sum|D| = %.6f)"
          % (szA, sDab / nC))
    print("  sum_b |sum_a D| / |C| = %.6f" % szB)
    print()
    # 顶层 a 的明细
    rows = sorted(da.items(), key=lambda kv: -kv[1][1])[:6]
    print("  %-6s %6s %12s %14s" % ("a", "n_b", "sum_b D", "sum_b D^2"))
    for a, v in rows:
        print("  %-6d %6d %12.2f %14.2f" % (a, v[2], v[0], v[1]))
    print()
    return dict(N=N, nC=nC, nQ=len(qs), na=na, nb=nb, sE=sE, sD=sD, sD2=sD2,
                sDab=sDab, DispA=DispA, DispB=DispB, gA=gA, gB=gB,
                cs=cs, ba=ba, bb=bb, allow=allow)


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))
        print("-" * 70)
