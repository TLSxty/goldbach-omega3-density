# l2diag.py —— 诊断 sum_Q D_Q^2 的构成
#
# 问题：P-BR 要求 sum_Q D_Q^2 <= gamma * sum_Q E_Q，实测 gamma ~ 0.63-0.77。
# 但 sum_Q D^2 = sumA - 2*sumAE + sumE2，其中 sumE2 可能远大于 sumE。
# 若 sumE2 很大而 sumD2 很小，说明存在大量抵消 —— 那么证明的关键就不是
# "D_Q 小"，而是 "A_Q 与 E_Q 在 1/phi 权重下高度同步"。本脚本量化这件事。
#
# 同时回答一个悬而未决的问题：小 Q（如 1681=41^2）的 A_Q 到底是 ~E_Q 还是远小？

import numpy as np
import sys
from math import isqrt


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    return np.nonzero(sieve(n))[0]


def build(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)

    # N-m 是素数  <=>  镜像区间 [N-HI, N-LO] 上的素数标记再反转
    base = N - HI
    pv = np.ones(LEN, dtype=bool)
    for p in sp:
        p = int(p)
        st = (-base) % p
        if base + st == p:
            st += p
        if st < LEN:
            pv[st::p] = False
    pv = pv[::-1]

    rough = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            rough[st::p] = False

    return z, LO, HI, LEN, sp, (pv & rough)


def run(N):
    z, LO, HI, LEN, sp, C = build(N)
    nC = int(C.sum())
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    rows = []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            A = int(C[st::Q].sum()) if st < LEN else 0
            phi = a * (a - 1) if a == b else (a - 1) * (b - 1)
            E = nC / float(phi)
            D = A - E
            rows.append((np.log(Q) / np.log(N), Q, a, b, A, E, D))

    nq = len(rows)
    sA = sum(r[4] for r in rows)
    sE = sum(r[5] for r in rows)
    sA2 = sum(r[4] * r[4] for r in rows)
    sAE = sum(r[4] * r[5] for r in rows)
    sE2 = sum(r[5] * r[5] for r in rows)
    sD2 = sum(r[6] * r[6] for r in rows)

    print("  #Q=%d" % nq)
    print("  sumA  = %.2f     (=%.6f |C|)" % (sA, sA / nC))
    print("  sumE  = %.2f     (=%.6f |C|)" % (sE, sE / nC))
    print("  sumA2 = %.4e" % sA2)
    print("  sumE2 = %.4e     (= %.1f x sumE)" % (sE2, sE2 / sE))
    print("  sumAE = %.4e" % sAE)
    print("  sumD2 = %.4e     (= %.6f |C|,  gamma = %.4f)"
          % (sD2, sD2 / nC, sD2 / sE))
    chk = sA2 - 2 * sAE + sE2          # 注意是 sumA2（平方和），不是 sumA
    print("  恒等式 sumA2-2sumAE+sumE2 = %.4e  (差 %.3e)" % (chk, abs(chk - sD2)))
    print("  sumA2/sumE2 = %.6f   （若 A 与 E 完全平方同步则为 1）" % (sA2 / sE2))
    print("  sumAE/sumE2 = %.6f   （若 A 与 E 在 1/phi 权重下完全同步则为 1）"
          % (sAE / sE2))
    print("  sumD2/sumE2 = %.6f   （抵消后剩下的比例）" % (sD2 / sE2))
    print()

    # 小 Q 抽查
    print("  --- 最小 5 个 Q 的 A vs E ---")
    for r in sorted(rows, key=lambda r: r[1])[:5]:
        print("    Q=%-7d (a=%3d,b=%4d) A=%-5d E=%.1f  D=%.1f"
              % (r[1], r[2], r[3], r[4], r[5], r[6]))
    print()

    # 谁贡献了 sumD2
    print("  --- 贡献 sumD2 最大的 12 个 Q ---")
    tot = 0.0
    for r in sorted(rows, key=lambda r: -r[6] * r[6])[:12]:
        tot += r[6] * r[6]
        print("    th=%.4f Q=%-8d (a=%3d,b=%4d) A=%-6d E=%.1f D=%+9.1f  D2=%9.3e  占%.1f%%"
              % (r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[6] * r[6],
                 100.0 * r[6] * r[6] / sD2))
    print("    前 12 名合计占 %.1f%%" % (100.0 * tot / sD2))
    print()

    # 按 theta 分档看 sumD2 与 sumE2
    print("  --- 按 theta 分档 ---")
    print("    theta带        nQ     sumD2占比   sumE2占比   gamma档")
    edges = [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        sel = [r for r in rows if lo < r[0] <= hi]
        if not sel:
            continue
        d2 = sum(r[6] * r[6] for r in sel)
        e2 = sum(r[5] * r[5] for r in sel)
        e1 = sum(r[5] for r in sel)
        print("    (%.2f,%.2f]  %5d   %7.1f%%   %7.1f%%   %.4f"
              % (lo, hi, len(sel), 100.0 * d2 / sD2, 100.0 * e2 / sE2,
                 d2 / e1 if e1 else float('nan')))
    print()


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))
