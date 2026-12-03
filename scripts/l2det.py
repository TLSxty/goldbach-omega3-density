# l2det.py —— 检验：a-层偏差 S_a 的「平滑部分」是不是一个可显式写出的确定性量
#
# 动机（04 §十三 / §九）：Gamma_A 从 1.42 涨到 68，而 Gamma_A ≈ c^2 * (sV2/sE)，
# 其中 c = |sum D| / sum E ≈ 2.8% 是系统性相对偏置。若平滑部分能被显式写出，
# 则 (L^2-a) 就只剩下「残差」，而残差实测落在随机模型值 1 附近。
#
# 猜测（本脚本要验的）：
#   E_ab 用的是 |C| / phi(ab)，但 m 是 z-粗糙数，ab 的两个素因子都 > z，
#   所以「m z-粗糙且 ab|m」的密度精确是 1/(ab)，不是 1/phi(ab)。
#       phi(ab) - ab = 1 - a - b
#       1/(ab) - 1/phi(ab) = (1 - a - b) / (ab * phi(ab))       < 0
#   因此确定性预测为
#       S_a^det = |C| * sum_b (1 - a - b) / (a*b*phi(ab))       < 0
#   再加上一条硬约束：若 a|N 或 b|N，则 N-abn == 0 (mod a 或 b)，A_ab = 0，
#   故模型值应取 0 而不是 |C|/(ab)。
#
# 输出的判据：
#   若  sum_a (S_a - S_a^det)^2 / sE  远小于  sum_a S_a^2 / sE  (即 ~1 量级)，
#   则平滑部分被解释，剩下的是一条「随机涨落」型命题。
#
# 用法：python l2det.py 7 8 [9]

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

    # N 的大素因子（> z），用于判断 a|N / b|N
    Nfac = []
    t = N
    for p in pp[pp > z]:
        p = int(p)
        if p * p > t:
            break
        while t % p == 0:
            Nfac.append(p)
            t //= p
    if t > 1:
        Nfac.append(t)
    Nfac = set(Nfac)

    rows = []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        S = 0.0        # sum_b (A_ab - E_ab)
        V = 0.0        # sum_b E_ab
        Mdet = 0.0     # sum_b 确定性模型值
        U = 0          # sum_b A_ab
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            A = int(C[st::Q].sum()) if st < LEN else 0
            phi = (a * (a - 1)) if a == b else ((a - 1) * (b - 1))
            E = nC / float(phi)
            S += A - E
            V += E
            U += A
            # 确定性模型：m z-粗糙且 ab|m 的密度是 1/(ab)；
            # 若 a|N 或 b|N 则 N-abn 恒被该素数整除，A 必为 0
            if (a in Nfac) or (b in Nfac):
                Mdet += 0.0
            else:
                Mdet += nC / float(a * b)
        rows.append((a, np.log(a), U, V, S, Mdet))

    R = np.array(rows, dtype=np.float64)
    la, U, V, S, Mdet = R[:, 1], R[:, 2], R[:, 3], R[:, 4], R[:, 5]
    na = len(rows)
    sE = V.sum()
    sS2 = float((S ** 2).sum())
    Ddet = Mdet - V
    Rres = S - Ddet
    sR2 = float((Rres ** 2).sum())

    # 对照：最佳标量偏置 c*(-V_a)
    cc = float((S * (-V)).sum() / (V ** 2).sum())
    sC2 = float(((S - cc * (-V)) ** 2).sum())

    print("N=%.0e  z=%d  |C|=%d  #a=%d" % (N, z, nC, na))
    print("  N 的大素因子(>z): %s" % sorted(Nfac))
    print("  sE        = %.4f" % sE)
    print("  sum S_a   = %.4f   (相对 sE: %+.5f)" % (S.sum(), S.sum() / sE))
    print("  sum S_a^det= %.4f   (相对 sE: %+.5f)" % (Ddet.sum(), Ddet.sum() / sE))
    print("  ---- 二阶矩（都除以 sE）----")
    print("  Gamma_A      = sum S_a^2 / sE            = %10.4f" % (sS2 / sE))
    print("  Gamma_scalar = sum (S_a + c V_a)^2 / sE  = %10.4f   (c=%+.5f)"
          % (sC2 / sE, -cc))
    print("  Gamma_det    = sum (S_a - S_a^det)^2/sE  = %10.4f" % (sR2 / sE))
    print("  降幅: 标量 %.2fx   确定性 %.2fx"
          % (sS2 / max(sC2, 1e-30), sS2 / max(sR2, 1e-30)))
    print()
    print("  ---- 逐 a 抽样（前 8 个 / 中间 4 个 / 后 4 个）----")
    idx = list(range(min(8, na))) + \
          list(range(na // 2, min(na // 2 + 4, na))) + \
          list(range(max(0, na - 4), na))
    print("      a      V_a        S_a        S_a^det    残差      残差/V_a")
    for i in idx:
        print("   %6d  %9.2f  %9.2f  %9.2f  %9.2f   %+.5f"
              % (int(R[i, 0]), V[i], S[i], Ddet[i], Rres[i],
                 Rres[i] / max(V[i], 1e-9)))
    print()
    return dict(N=N, na=na, sE=sE, gA=sS2 / sE, gc=sC2 / sE, gd=sR2 / sE)


if __name__ == "__main__":
    args = sys.argv[1:] or ["7", "8"]
    out = []
    for e in args:
        out.append(run(10 ** int(e)))
    print("=" * 76)
    print("汇总")
    print("  N        #a     Gamma_A   Gamma_scalar  Gamma_det   确定性降幅")
    for d in out:
        print("  %-8.0e %-6d %-9.4f %-13.4f %-11.4f %.2fx"
              % (d["N"], d["na"], d["gA"], d["gc"], d["gd"], d["gA"] / max(d["gd"], 1e-30)))
    print()
    print("判据：")
    print("  Gamma_det ≈ 1  -> 平滑部分被显式解释，(L^2-a) 退化为随机涨落型命题")
    print("  Gamma_det >> 1 -> 确定性模型没抓住主项，需要另找机制")
