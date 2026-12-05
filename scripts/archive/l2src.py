# l2src.py —— 涨落从哪来？把「N-m 是素数」换成可算的筛法条件做对照
#
# P-BR* 的核心量是 D_Q = A_Q - |C|/Q，其规模恰好是 sqrt(E_Q)（Poisson 尺度）。
# 但实测 Gamma ≈ 0.68，比"独立 Bernoulli"预测的 (1-p) ≈ 0.9 更低，
# 且 |z|>3 几乎为零（尾部被截断）—— 这两个现象都还没有解释。
#
# 本脚本做四个对照，判断涨落的来源：
#   V0  m z-粗糙                              （完全不看 N-m：纯确定性筛计数）
#   V1  m z-粗糙 且 N-m y-粗糙, y=2000         （N-m 换成深度筛：仍是确定性筛计数）
#   V2  m z-粗糙 且 N-m y-粗糙, y=50000        （筛得更深，逼近素数）
#   V3  m z-粗糙 且 N-m 素数                   （真实设定）
#
# 若 V0/V1/V2 的 Gamma ≈ 0 而 V3 ≈ 0.7，则涨落完全来自"素性"，
#   且 0.7 < (1-p) 说明亚 Poisson 是素性本身的性质（不是筛法副作用）。
# 若 V1/V2 也给出 O(1) 的 Gamma，则涨落来自筛法，那是可计算/可证明的地盘。
#
# 用法：python l2src.py 8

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
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def build_C(N, z, yrough=None, prime_side=False):
    """返回 (C 布尔数组, LO, LEN)。C[i] = 1 表示 m = LO+i 合格。"""
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    C = np.ones(LEN, dtype=bool)

    # m 必须 z-粗糙：排除 m ≡ 0 mod p, p <= z
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False

    # m 必须是素数（p = N-m 是素数）：排除 m ≡ 0 mod p, p <= sqrt(HI)
    if prime_side:
        base = N - LO
        for p in sp:
            p = int(p)
            st = base % p
            if base - st == p:
                st += p
            if st < LEN:
                C[st::p] = False

    # N-m 必须 y-粗糙：排除 m ≡ N mod p, p <= y
    if yrough:
        base = N - LO
        for p in sp[sp <= yrough]:
            p = int(p)
            st = base % p
            if base - st == p:
                st += p
            if st < LEN:
                C[st::p] = False

    return C, LO, LEN


def psmooth(N, z, yrough, prime_side):
    """C 上乘 N-m 的筛前提「m 本身 z-粗糙」已含；这里是 p 侧（m 素）与 y-粗糙。"""
    LEN = 2 * N // 3 - (N // 3 + 1) + 1
    nobs = np.ones(LEN, dtype=bool)
    sp = primes_upto(isqrt(2 * N // 3) + 1)
    if prime_side:
        base = N - (N // 3 + 1)
        for p in sp:
            p = int(p)
            st = base % p
            if base - st == p:
                st += p
            if st < LEN:
                nobs[st::p] = False
    if yrough:
        base = N - (N // 3 + 1)
        for p in sp[sp <= yrough]:
            p = int(p)
            st = base % p
            if base - st == p:
                st += p
            if st < LEN:
                nobs[st::p] = False
    return nobs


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


def run(N, tag, z, yrough=None, prime_side=False):
    N = int(N)
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    LO = N // 3 + 1
    rgh = np.ones(2 * N // 3 - LO + 1, dtype=bool)
    for p in primes_upto(z):
        p = int(p)
        st = (-LO) % p
        if st < len(rgh):
            rgh[st::p] = False
    side = psmooth(N, z, yrough, prime_side)
    C = rgh & side
    nC = int(C.sum())
    Nf = bigfac(N, z)
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    A, E = [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            cnt = int(C[st::Q].sum()) if st < len(C) else 0
            if (a in Nf) or (b in Nf):
                cnt = 0
                e = 0.0
            else:
                e = nC / float(Q)
            A.append(cnt)
            E.append(e)

    A = np.array(A, dtype=np.float64)
    E = np.array(E, dtype=np.float64)
    D = A - E
    sE = E.sum()
    sD2 = (D * D).sum()
    G = sD2 / sE if sE > 0 else float("nan")
    # 独立 Bernoulli 的预测值：1 - p，p = |C|/LEN
    p = nC / float(len(C))
    print("  %-34s |C|=%-9d #Q=%-6d ΣA/|C|=%.6f  M/|C|=%.6f  Γ=%-9.5f  (1-p)=%.3f"
          % (tag, nC, len(A), A.sum() / nC, sE / nC, G, 1 - p))
    # 归一化偏差的尾部
    mask = E > 1.0
    if mask.any():
        zq = D[mask] / np.sqrt(E[mask])
        print("       z_Q: 均值 %+.4f  std %.4f  |z|>2 %.3f%%  |z|>3 %.3f%%"
              % (zq.mean(), zq.std(), 100 * (np.abs(zq) > 2).mean(),
                 100 * (np.abs(zq) > 3).mean()))
    return G


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        N = 10 ** e
        z = int(round(N ** 0.2))
        print("=" * 108)
        print("N=%.0e   z=%d" % (N, z))
        run(N, "V0 m粗糙（不看 N-m）", z)
        run(N, "V1 + N-m 2000-粗糙", z, yrough=2000)
        run(N, "V2 + N-m 50000-粗糙", z, yrough=50000)
        run(N, "V3 + N-m 素数  ← 真实设定", z, prime_side=True)
