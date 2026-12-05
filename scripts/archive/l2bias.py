# l2bias.py —— 判定 a-層漂移的来源：是 1/phi(Q) 口径伪影，还是真的乘性偏置
#
# 上一版 l2var.py 发现 S_a/SD_a 随 a 单调漂移（a 小负、a 大正）。
# 两个竞争解释：
#   (H1) 只是 1/phi(Q) 口径：1/phi(ab) = (1/(ab))(1-1/a)^-1 (1-1/b)^-1，
#        修正因子随 a 变小而变大，于是小 a 层的 E 系统性偏高 → S_a 偏负。
#        若是这个解释，换成 1/Q 口径后漂移应基本消失。
#   (H2) 真正的乘性偏置：A_Q ~ w(Q) E_Q，w 是一个非平凡的乘性函数。
#        若是这个解释，换口径只能改变漂移的斜率，不能消掉它。
#
# 本脚本对【两套口径】各算一遍 S_a 与 z_a=S_a/SD_a，并分 a 桶打印。
# 另外再拟合 S_a ~ (c0 + c1 log a) E_a，看残差能降多少。
#
# 用法：python l2bias.py 8

import numpy as np
import sys
from math import isqrt

I_CONST = 0.182383921175296
ALLOW = 0.30 - I_CONST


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


def build_C(N):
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
    return z, LO, HI, Cm, int(Cm.sum())


def run(N):
    z, LO, HI, C, nC = build_C(N)
    LEN = HI - LO + 1
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    lay = {}   # a -> [list of (A, Ephi, Eplain, loga)]
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        bs = pp[(pp >= a) & (pp <= Bm)]
        if bs.size == 0:
            continue
        A = 0
        Ep = 0.0
        Eq = 0.0
        for b in bs:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            A += int(C[st::Q].sum()) if st < LEN else 0
            phi = a * (a - 1) if a == b else (a - 1) * (b - 1)
            Ep += nC / float(phi)
            Eq += nC / float(Q)
        lay[a] = [A, Ep, Eq]

    na = len(lay)
    print("  #a=%d" % na)

    for tag, idx in (("phi", 1), ("plain", 2)):
        S = np.array([lay[a][0] - lay[a][idx] for a in sorted(lay)])
        E = np.array([lay[a][idx] for a in sorted(lay)])
        av = np.array([a for a in sorted(lay)], dtype=float)
        sE = E.sum()
        sS2 = float((S * S).sum())
        # 常数偏置
        lam0 = float((S * E).sum() / (E * E).sum())
        R0 = S - lam0 * E
        # 线性（log a）偏置
        X = np.stack([E, E * np.log(av)], axis=1)
        coef, *_ = np.linalg.lstsq(X, S, rcond=None)
        R1 = S - X @ coef
        # log Q 形式的偏置（Q 用 ab 的几何均值近似：sqrt(a*Bm)）
        print("  === 口径 %s ===" % tag)
        print("     sE/|C|=%.6f  Gamma_A=%.4f" % (sE / nC, sS2 / sE))
        print("     常数 lambda=%+.5f  ->  Gamma_R=%.4f" % (lam0, float((R0 * R0).sum()) / sE))
        print("     (log a) 系数 %.5f, %.5f  ->  Gamma_R=%.4f"
              % (coef[0], coef[1], float((R1 * R1).sum()) / sE))
        zz = S / np.sqrt(E)
        print("     z_a: mean %+.4f std %.4f" % (zz.mean(), zz.std()))
        edges = [int(x) for x in np.quantile(av, [0, .25, .5, .75, 1.0])]
        for k in range(4):
            lo, hi = edges[k], edges[k + 1] + 1
            m = (av >= lo) & (av < hi)
            print("       a in [%3d,%3d] n=%2d  mean z=%+.3f  S/E=%+.5f  sumE/|C|=%.5f"
                  % (lo, hi - 1, int(m.sum()), zz[m].mean(),
                     (S[m].sum() / E[m].sum()) if E[m].sum() else 0, E[m].sum() / nC))
    print()


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        args = ["8"]
    for e in args:
        run(10 ** int(e))
