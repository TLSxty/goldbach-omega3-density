# l2bfi.py —— 用【真正已知的定理】能覆盖到哪一步？
#
# 已知定理（严格可引用）：
#   (BV)  Bombieri–Vinogradov: 对【所有】模数 q <= N^{1/2-eps}，
#         Sum_{q<=Q} max_a |psi(x;q,a) - x/phi(q)| << x/(log x)^A.
#         —— 不需要 well-factorable，覆盖全部 q。
#   (BFI) Bombieri–Friedlander–Iwaniec / Maynard 2020 Thm A:
#         对 well-factorable 权（2 次，Lambda = Lambda_1 * Lambda_2，
#         每个因子支撑在 [1, M]，层 M^2），水平 N^{4/7}.
#         —— 我们的 Q = ab 若要求两个素因子都 <= M = N^{2/7}，
#            则权 1_S 是两次卷积，水平 M^2 = N^{4/7}，正好落在 BFI 内。
#
# 因此【已知定理真正覆盖】的模数集合是：
#        flex = { Q <= N^{1/2} }  ∪  { Q = ab : b <= N^{2/7} }
# 其余模数只能用免费界 F_Q(u_Q)，u_Q = sqrt(X_Q)。
#
# 本脚本算： bound = Sum_{flex} E_Q + Sum_{非 flex} F_Q  / |C| ，与 0.30 比较。
#
# 用法：python l2bfi.py 8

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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Qs=Qs, As=As, Bs=Bs)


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
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
        pr = primes_upto(u)
        for p in pr:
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
    N, z, nC, Qs, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['Bs']
    E = nC / Qs.astype(float)
    F = exact_F(d).astype(float)
    lN = log(N)

    print("=" * 100)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^{%.4f}"
          % (N, z, nC, len(Qs), Qs.max(), log(Qs.max()) / lN))
    print("  全 AP: %.4f   全免费界: %.4f   门槛: 0.30"
          % (E.sum() / nC, F.sum() / nC))
    print()
    print("  %-26s %-8s %-11s %-11s %-10s %-8s"
          % ("flex 集合（已知定理覆盖）", "#flex", "E_flex/|C|", "F_rest/|C|", "total", "verdict"))

    cases = [
        ("BV only: Q<=N^0.5", Qs <= N ** 0.5),
        ("BFI only: b<=N^{2/7}", Bs <= N ** (2.0 / 7.0)),
        ("BV u BFI  ← 真实已知", (Qs <= N ** 0.5) | (Bs <= N ** (2.0 / 7.0))),
        ("若 BFI 到 b<=N^0.30", (Qs <= N ** 0.5) | (Bs <= N ** 0.30)),
        ("若 BFI 到 b<=N^0.32", (Qs <= N ** 0.5) | (Bs <= N ** 0.32)),
        ("若 BFI 到 b<=N^0.34", (Qs <= N ** 0.5) | (Bs <= N ** 0.34)),
        ("若 BFI 到 b<=N^0.36", (Qs <= N ** 0.5) | (Bs <= N ** 0.36)),
        ("若 BFI 到 b<=N^0.38", (Qs <= N ** 0.5) | (Bs <= N ** 0.38)),
        ("若 BFI 到 b<=N^0.40 (=全)", (Qs <= N ** 0.5) | (Bs <= N ** 0.40)),
        ("参照: 全 AP", np.ones(len(Qs), bool)),
        ("参照: 全免费", np.zeros(len(Qs), bool)),
    ]
    for name, flex in cases:
        tot = E[flex].sum() + F[~flex].sum()
        print("  %-26s %-8d %-11.4f %-11.4f %-10.4f %-8s"
              % (name, int(flex.sum()), E[flex].sum() / nC, F[~flex].sum() / nC,
                 tot / nC, "PASS" if tot / nC <= 0.30 else "FAIL"))
    print()

    # 临界 b 上界：使 bound 恰好 = 0.30 的最小 M
    print("  反解：需要 BFI 覆盖到 b <= N^mu 才够，求最小 mu")
    best = None
    for mu in np.arange(0.20, 0.41, 0.005):
        flex = (Qs <= N ** 0.5) | (Bs <= N ** mu)
        tot = (E[flex].sum() + F[~flex].sum()) / nC
        if tot <= 0.30:
            best = (mu, tot); break
    if best:
        print("    mu* = %.3f  (bound = %.4f, 门槛 0.30)" % best)
        print("    对照：BFI 现给 mu = 2/7 = %.4f" % (2.0 / 7.0))
    else:
        print("    在 mu<=0.40 内无解")
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
