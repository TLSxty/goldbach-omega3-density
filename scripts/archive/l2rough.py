# l2rough.py —— (L^2-a) 的正确主项版本：ab-模型 + 局部因子拟合
#
# 背景（04 文档 §十二/§十三）：
#   旧主项 E_Q = |C|/phi(Q) 是「削减剩余类」的密度，但 m 是 z-粗糙数，
#   ab|m 时 a,b 本身 > z，所以 a,b 对 m 不构成排除 —— 密度应当是 1/(ab)，不是 1/phi(ab)。
#   两者差 (1-a-b)/(ab*phi(ab)) < 0，正是实测的 2% 系统性负偏。
#
# 本脚本做三件事：
#   (1) 用 E0_Q = |C|/(ab) 做主项，重算 Gamma；看它是否 K 尺度都 O(1)。
#   (2) 拟合局部因子：E1_Q = |C|*(1/a+1/b)/(ab)。
#       奇异级数预测 theta = +1（因为基线集合在 q=a 处有 (1-1/a) 的排除，
#       而 abn 集合在 q=a 处没有排除，故比值 = (1-1/a)^{-1} ~ 1+1/a）。
#       若拟合出的 theta 接近 +1，则「平滑部分」被机理完全解释。
#   (3) 给出端到端界：sumA <= sumE + sqrt(#a*Gamma*sumE)，与 0.30|C| 比较。
#
# 用法：python l2rough.py 7 8 9      （参数是指数）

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
    """C[i] = 1  <=>  N-(LO+i) 是素数 且  (LO+i) 是 z-粗糙。"""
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
    """N 的 > z 的素因子集合。"""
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


def run(e, verbose=True):
    N = 10 ** e
    z = int(round(N ** 0.2))
    C, LO, LEN = build_C(N, z)
    nC = int(C.sum())
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Nf = bigfac(N, z)

    A = []
    E0 = []
    E1 = []
    AA = []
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
            # a|N 或 b|N => N-abn 被该素数整除 => 必为合数（N-abn 远大于该素数）
            if (a in Nf) or (b in Nf):
                cnt = 0
            A.append(cnt)
            AA.append(a)
            E0.append(nC / float(Q))
            E1.append(nC * (1.0 / a + 1.0 / b) / float(Q))

    A = np.array(A, dtype=np.float64)
    E0 = np.array(E0, dtype=np.float64)
    E1 = np.array(E1, dtype=np.float64)
    AA = np.array(AA)

    uq, inv = np.unique(AA, return_inverse=True)
    na = len(uq)
    s0 = np.bincount(inv, weights=(A - E0), minlength=na)   # 纯 ab-模型的 a-层残差
    s1 = np.bincount(inv, weights=E1, minlength=na)         # 局部因子的 a-层形状
    V0 = np.bincount(inv, weights=E0, minlength=na)

    sE0 = E0.sum()
    theta = float((s0 * s1).sum() / (s1 * s1).sum())
    g0 = float((s0 ** 2).sum() / sE0)
    g1 = float(((s0 - theta * s1) ** 2).sum() / sE0)
    # 对照：纯标量偏置
    cc = float((s0 * (-V0)).sum() / (V0 ** 2).sum())
    gc = float(((s0 + cc * V0) ** 2).sum() / sE0)

    sumA = A.sum()
    out = []
    for tag, extra, g in (("ab", 0.0, g0),
                          ("ab+theta", theta * sE1_sum(E1), g1)):
        pass

    sE1 = E1.sum()
    rows = []
    for tag, main, g in (
            ("ab        ", sE0, g0),
            ("ab+theta*1", sE0 + theta * sE1, g1),
            ("ab+scalar ", sE0 + cc * (-1) * sE0, gc)):
        bd = main + float(np.sqrt(na * g * sE0))
        rows.append((tag, main / nC, g, bd / nC))

    if verbose:
        print("N=%.0e  z=%d  |C|=%d  #Q=%d  #a=%d  N的大素因子=%s"
              % (N, z, nC, len(A), na, sorted(Nf)))
        print("  sumA/|C|      = %.6f" % (sumA / nC))
        print("  sumE0/|C|     = %.6f   (= sum 1/(ab))" % (sE0 / nC))
        print("  (sumA-sumE0)/|C| = %+.6f" % ((sumA - sE0) / nC))
        print("  theta*        = %+.5f     (-1 的奇异级数预测: +1)" % theta)
        print("  Gamma(ab)     = %.4f" % g0)
        print("  Gamma(ab+theta) = %.4f" % g1)
        print("  Gamma(ab+scalar)= %.4f   (c=%+.5f)" % (gc, cc))
        print()
        print("  端到端：sumA <= 主项 + sqrt(#a*Gamma*sumE0)   目标 0.30")
        print("     %-12s %-10s %-9s %-10s %-8s"
              % ("模型", "主项/|C|", "Gamma", "界/|C|", "余量"))
        for tag, mn, g, bd in rows:
            print("     %-12s %-10.5f %-9.4f %-10.5f %-8.2f"
                  % (tag, mn, g, bd, (0.30 - bd) / max(0.30 - bd, 1e-9) * 0 + (0.30 - mn)))
        print()
    return dict(N=N, nC=nC, nQ=len(A), na=na, sumA=sumA, sE0=sE0,
                theta=theta, g0=g0, g1=g1, gc=gc)


def sE1_sum(E1):
    return float(E1.sum())


if __name__ == "__main__":
    exps = sys.argv[1:] or ["7", "8"]
    res = [run(int(e)) for e in exps]
    print("=" * 84)
    print("跨尺度汇总")
    print("  %-8s %-9s %-5s %-10s %-10s %-9s %-9s %-9s"
          % ("N", "|C|", "#a", "sumA/|C|", "sum1/ab", "theta", "Gam(ab)", "Gam(th)"))
    for d in res:
        print("  %-8.0e %-9d %-5d %-10.6f %-10.6f %+9.5f %-9.4f %-9.4f"
              % (d["N"], d["nC"], d["na"], d["sumA"] / d["nC"],
                 d["sE0"] / d["nC"], d["theta"], d["g0"], d["g1"]))
    print()
    print("判据：")
    print("  theta ≈ +1 且 Gam(th) ≈ 1 且跨尺度不漂 -> 平滑部分由局部因子解释，")
    print("  剩下的是纯 Poisson 涨落，(L^2-a) 成为『标准的 L^2 偏差在 Poisson 尺度』命题。")
