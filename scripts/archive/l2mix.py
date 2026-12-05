# l2mix.py —— 关键权衡：只对"可认证 well-factorable"的子集用 AP，其余用免费界
#
# 背景：
#   AP 主项 E_Q = |C|/Q，免费界 F_Q(u_Q)，u_Q = sqrt(X_Q)（区间型可证筛深）。
#   全用 AP：SumE/|C| = 0.1580   |   全用免费界：SumF/|C| = 0.3849   （门槛 0.30）
#
#   若只能对 S 的一个子集 S_flex 用 AP（例如满足 well-factorable 判据的那些），
#   则 bound = Sum_{S_flex} E + Sum_{S\S_flex} F。
#
#   本脚本对 alpha ∈ {1/3, 0.35, 0.40, 0.45} 计算：
#     Q 的某个真因子 d 落在 [Q^alpha, Q^{1-alpha}] 内 ⟹ 记为 flex
#   （Q = ab, a<=b，真因子只有 a, b；b >= Q^{1/2}，故只需检查 a）
#
# 用法：python l2mix.py 8

import numpy as np
import sys
from math import log, sqrt


def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]: s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    if n < 2: return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def build(N):
    N = int(N); z = int(round(N ** 0.2))
    LO = N // 3 + 1; HI = 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, dtype=bool); rghv[0] = False
    for p in primes_upto(z): rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())
    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    tri = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            tri.append((a, int(b)))
    tri.sort(key=lambda t: t[0] * t[1])
    Qs = np.array([a * b for a, b in tri], dtype=np.int64)
    As = np.array([a for a, b in tri], dtype=np.int64)
    Bs = np.array([b for a, b in tri], dtype=np.int64)
    return dict(N=N, z=z, LO=LO, HI=HI, Cm=Cm, nC=nC, Qs=Qs, As=As, Bs=Bs)


def exact_F(d):
    N, LO, HI, z, Qs = d['N'], d['LO'], d['HI'], d['z'], d['Qs']
    pz = primes_upto(z)
    out = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q); c1 = (LO + Q - 1) // Q; c2 = HI // Q
        if c2 < c1: continue
        X = c2 - c1 + 1
        u = int(sqrt(X))
        ok = np.ones(X, dtype=bool)
        for p in pz:
            p = int(p); st = (-c1) % p
            if st < X: ok[st::p] = False
        for p in pz:
            p = int(p)
            if Q % p == 0: continue
            if N % p == 0: continue
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
        if u > z:
            for p in primes_upto(u):
                p = int(p)
                if p <= z: continue
                if Q % p == 0: continue
                r = (N % p) * pow(Q % p, p - 2, p) % p
                st = (r - c1) % p
                if st < X: ok[st::p] = False
        out[i] = int(ok.sum())
    return out


def run(N):
    d = build(N)
    N, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    E = nC / Qs.astype(float)
    F = exact_F(d).astype(float)
    X = np.array([(d['HI'] // int(q)) - ((d['LO'] - 1) // int(q)) for q in Qs], dtype=float)

    print("=" * 100)
    print("N=%.0e z=%d |C|=%d #Q=%d  Qmax=%d" % (N, z, nC, len(Qs), Qs.max()))
    print("  全 AP:    SumE/|C| = %.4f" % (E.sum() / nC))
    print("  全免费界: SumF/|C| = %.4f   (门槛 0.30)" % (F.sum() / nC))
    print()
    print("  %-7s %-9s %-12s %-12s %-12s %-9s"
          % ("alpha", "#flex", "E_flex/|C|", "F_rest/|C|", "total", "verdict"))
    for alpha in [1.0 / 3.0, 0.35, 0.40, 0.45, 0.50]:
        lo = np.power(Qs.astype(float), alpha)
        hi = np.power(Qs.astype(float), 1.0 - alpha)
        flex = (As >= lo) & (As <= hi)
        tot = E[flex].sum() + F[~flex].sum()
        print("  %-7.3f %-9d %-12.4f %-12.4f %-12.4f %-9s"
              % (alpha, int(flex.sum()), E[flex].sum() / nC,
                 F[~flex].sum() / nC, tot / nC,
                 "PASS" if tot / nC <= 0.30 else "FAIL"))
    print()
    print("  参照：alpha=0.5 时 flex = (a <= sqrt(Q))，恒真（因 a<=b），即全 AP。")
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
