# l2multi.py —— 跨尺度检验：a-层漂移的「log a 律」是不是普适的
#
# 背景（04 文档 §九）：把 a-层和 S_a = sum_b D_ab 拟合成
#       S_a  ~  E_a * (c0 + c1 * log a)
# 时，1e8 处 Gamma_R（残差离散度）从 2.456 降到 0.70。
#
# 关键问题：这个拟合是不是「过拟合一个尺度」？
#   - 若 c0, c1 在三尺度上稳定，且 Gamma_R 都 ~O(1)，
#     则 P-BR 可以强化成一条更干净、更可检验的命题（见文末）：
#        「去掉 log a 漂移后，C_N 在双素数模数上的偏差是 Poisson 的」
#   - 若 c0, c1 漂移，或 Gamma_R 随 N 增长，则 §九 的拟合只是拟合，不能写进命题。
#
# 用法：python l2multi.py 7 8 9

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
    return C, LO, HI, LEN


def run(N):
    z = int(round(N ** 0.2))
    C, LO, HI, LEN = build_C(N, z)
    nC = int(C.sum())
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    rows = []          # (a, log a, A, E)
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
            phi = (a * (a - 1)) if a == b else ((a - 1) * (b - 1))
            rows.append((a, np.log(a), cnt, nC / float(phi)))

    R = np.array(rows, dtype=np.float64)
    a_arr, la, A, E = R[:, 0], R[:, 1], R[:, 2], R[:, 3]
    nQ = len(rows)
    sE = E.sum()
    sD2 = float(((A - E) ** 2).sum())
    sA2 = float((A ** 2).sum())

    # 按 a 聚合
    ua = np.unique(a_arr)
    na = ua.size
    S = np.zeros(na)
    EA = np.zeros(na)
    for i, av in enumerate(ua):
        m = a_arr == av
        S[i] = (A[m] - E[m]).sum()
        EA[i] = E[m].sum()
    la_u = np.log(ua)

    def fit(basis):
        # 最小二乘 S ~ sum_j coef_j * basis_j(EA, la)
        Xm = np.column_stack(basis)
        coef, *_ = np.linalg.lstsq(Xm, S, rcond=None)
        Rres = S - Xm @ coef
        return coef, float((Rres ** 2).sum())

    gA = float((S ** 2).sum()) / sE

    c0c, r0 = fit([EA])
    c1c, r1 = fit([EA, EA * la_u])
    c2c, r2 = fit([EA, EA * la_u, EA * la_u ** 2])

    print("N=%d  z=%d  |C|=%d  #Q=%d  #a=%d" % (N, z, nC, nQ, na))
    print("  sumA/|C|      = %.6f" % (A.sum() / nC))
    print("  sE/|C|        = %.6f" % (sE / nC))
    print("  sumD/|C|      = %.6f" % ((A - E).sum() / nC))
    print("  Gamma_full(Q) = %.4f   (= sumD2/sE)" % (sD2 / sE))
    print("  Gamma_A       = %.4f   (= sum S_a^2 / sE)" % gA)
    print("  -- 拟合 S_a，逐级加项 --")
    print("     常数     c0=%.6f                  Gamma_R=%.4f  (降 %.2fx)"
          % (c0c[0], r0 / sE, gA / max(r0 / sE, 1e-30)))
    print("     1+log    c0=%+.6f c1=%+.6f  Gamma_R=%.4f  (降 %.2fx)"
          % (c1c[0], c1c[1], r1 / sE, gA / max(r1 / sE, 1e-30)))
    print("     1+log+^2 c0=%+.6f c1=%+.6f c2=%+.6f Gamma_R=%.4f  (降 %.2fx)"
          % (c2c[0], c2c[1], c2c[2], r2 / sE, gA / max(r2 / sE, 1e-30)))
    print("  -- 变号点 --")
    if abs(c1c[1]) > 1e-12:
        print("     c0 + c1 log a = 0  ==>  a = exp(%.4f) = %.1f"
              % (-c1c[0] / c1c[1], np.exp(-c1c[0] / c1c[1])))
    print()

    # 分层 CS 的界（用残差），看是否仍远低于允许
    allow = 0.30 - 0.182383921175296
    for name, res, coef in (("常数", r0, c0c), ("1+log", r1, c1c)):
        # 保守：|c0|*sE + sqrt(#a * r)
        bound = abs(coef[0]) * sE + np.sqrt(na * res)
        print("  [%s] 保守界/|C| = %.6f  占允许(%.6f) = %.2f%%"
              % (name, bound / nC, allow, 100 * bound / nC / allow))
    print()
    return dict(N=N, nQ=nQ, na=na, gA=gA, c0=c0c[0], c1=c1c[1],
                gr1=r1 / sE, c0b=c1c[0], c1b=c1c[1], gr2=r2 / sE)


if __name__ == "__main__":
    args = sys.argv[1:] or ["7", "8", "9"]
    out = []
    for e in args:
        out.append(run(10 ** int(e)))
    print("=" * 74)
    print("跨尺度汇总")
    print("  N        #Q     #a     Gamma_A   c0(1+log)  c1(1+log)  Gamma_R")
    for d in out:
        print("  %-8.0e %-6d %-6d %-9.4f %+10.6f %+10.6f %-.4f"
              % (d["N"], d["nQ"], d["na"], d["gA"], d["c0b"], d["c1b"], d["gr1"]))
    print()
    print("判据：")
    print("  c1 稳定 -> log a 漂移是『律』，可以写进命题；")
    print("  c1 漂移 -> 只是拟合，不许写进命题。")
