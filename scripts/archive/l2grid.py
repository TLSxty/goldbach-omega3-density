# l2grid.py —— (alpha, theta) 二维权衡表 + 找最优切法
#
#   flex(Q) := Q 有真因子 d 满足 Q^alpha <= d <= Q^{1-alpha}
#              （Q = ab, a<=b，只需查 a：a>=Q^alpha 且 b=Q/a<=Q^{1-alpha} 即 a>=Q^alpha）
#   判据     : bound = Sum_{Q<=N^theta 且 flex} E_Q + Sum_{其余} F_Q(u_Q) <= 0.30|C|
#
#   目的：找出「需要多高的 AP 水平」与「需要多严的平衡条件」之间的真实权衡，
#         并与文献对照：BFI 4/7=0.5714，Maynard 3/5=0.600，Pascadi 5/8=0.625。
#
# 用法：python l2grid.py 8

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
    return dict(N=N, z=z, LO=LO, HI=HI, Cm=Cm, nC=nC, Qs=Qs, As=As)


def exact_F(d):
    """F_Q(u_Q), u_Q = floor(sqrt(X_Q))：c 与 N-Qc 双侧筛到 u_Q（= 可证层）"""
    N, LO, HI, z, Qs = d['N'], d['LO'], d['HI'], d['z'], d['Qs']
    pz = primes_upto(z)
    pr = primes_upto(int(sqrt(HI // Qs.min())) + 2)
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
        for p in pr:
            p = int(p)
            if p <= z or p > u: continue
            if Q % p == 0: continue
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
        out[i] = int(ok.sum())
    return out


def run(N):
    d = build(N)
    N, z, nC, Qs, As = d['N'], d['z'], d['nC'], d['Qs'], d['As']
    E = nC / Qs.astype(float)
    F = exact_F(d).astype(float)
    lN = log(N)
    lQ = np.log(Qs.astype(float))

    print("=" * 104)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Qmax=%d=N^{%.4f}"
          % (N, z, nC, len(Qs), Qs.max(), log(Qs.max()) / lN))
    print("  全 AP: %.11f   全免费界: %.11f" % (E.sum() / nC, F.sum() / nC))
    print()
    ALPHAS = [1.0 / 3.0, 0.38, 0.42, 0.45, 0.48]
    THETAS = [0.40, 0.45, 0.50, 0.525, 0.545, 0.555, 0.5714, 0.60, 0.625, 0.65]
    print("  bound/|C|  （行=alpha 平衡条件，列=theta AP 水平；PASS 门槛 0.30）")
    print("  %-7s %s" % ("alpha", "".join("%-9.4f" % t for t in THETAS)))
    for alpha in ALPHAS:
        flex = (lQ * alpha <= lQ * 0.0 + np.log(As.astype(float))) & \
               (np.log(As.astype(float)) <= lQ * (1.0 - alpha))
        # 直接判 a >= Q^alpha（a<=b 自动保证 a <= Q^{1-alpha}；已在上游检查 a^2>b 不可能）
        flex = (np.log(As.astype(float)) >= alpha * lQ)
        row = "  %-7.3f" % alpha
        for theta in THETAS:
            useAP = flex & (lQ <= theta * lN)
            tot = (E[useAP].sum() + F[~useAP].sum()) / nC
            row += "%-9.4f" % tot
        print(row)
    print()
    print("  逐 alpha 的最优 theta（使 bound<=0.30 的最小 theta）：")
    for alpha in [0.0, 0.30, 0.35, 0.38, 0.40, 0.42, 0.44, 0.45, 0.46, 0.47, 0.48, 0.50]:
        flex = (np.log(As.astype(float)) >= alpha * lQ) if alpha > 0 else np.ones(len(Qs), bool)
        best = None
        for theta in np.arange(0.30, 0.66, 0.005):
            useAP = flex & (lQ <= theta * lN)
            tot = (E[useAP].sum() + F[~useAP].sum()) / nC
            if tot <= 0.30:
                best = (theta, tot); break
        if best:
            print("    alpha=%-5.2f  theta*=%.3f  bound=%.4f" % (alpha, best[0], best[1]))
        else:
            print("    alpha=%-5.2f  在 theta<=0.655 内无解" % alpha)
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
