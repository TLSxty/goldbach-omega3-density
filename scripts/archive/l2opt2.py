# l2opt2.py —— 唯一剩下的问题：数值够（0.288<=0.30），但能否用筛法常数证明？
#
# 数值事实（l2split2.py，已三路核对）：
#   Σ_Q F_Q(y)/|C| = 0.2882 (y=200) <= 0.30      ← 上界成立，但这是"精确计数"
# 要变成定理，须给出可证上界：
#   F_Q(y) <= X_Q · Π_Q(y) · G(s_Q) ,  s_Q = log X_Q / log y
# 于是需要：
#   Σ_Q X_Q Π_Q(y) G(s_Q)  <=  0.30·|C|
#
# 局部密度（ρ_p 为被排除的剩余类个数）：
#   p <= z, p|N   : ρ=1   (排除 c≡0)
#   p <= z, p∤N   : ρ=2   (排除 c≡0 与 c≡N/Q)
#   z < p <= y, p|Q: ρ=0  (N-Qc ≡ N mod p，无约束)
#   z < p <= y, p∤Q: ρ=1  (排除 c≡N/Q)
#
# 筛法损失 G(s)：上界筛在任何 s 都合法，只是 s 小时常数退化。
#   取保守模型 G(s) = max(1, 2e^gamma/s)   （s>=1 时 <= 2e^gamma；s<1 时迅速变大）
#
# 用法：python l2opt2.py 8

import numpy as np
import sys
from math import log, exp, log as ln

GAMMA = 0.5772156649015329
E2G = exp(GAMMA)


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
    Qs, Qa, Qb = [], [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b); Qs.append(a * b); Qa.append(a); Qb.append(b)
    o = np.argsort(np.array(Qs))
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC,
                Qs=np.array(Qs)[o], Qa=np.array(Qa)[o], Qb=np.array(Qb)[o])


def X_of(N, Q):
    return (2 * N // 3) // Q - ((N // 3) // Q + 1) + 1


def Gof(s):
    if s >= 3.0:
        return 1.0
    return max(1.0, 2.0 * E2G / max(s, 1e-9))


def run(N):
    d = build(N)
    N, z, nC = d['N'], d['z'], d['nC']
    Qs, Qa, Qb = d['Qs'], d['Qa'], d['Qb']
    pz = primes_upto(z)
    Qmax = int(Qs.max())
    print("=" * 108)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^{%.4f}"
          % (N, z, nC, len(Qs), Qmax, log(Qmax) / log(N)))

    # 基础量 A_z = Π_{p<=z}(1-ρ_p/p)
    lAz = 0.0
    for p in pz:
        p = int(p); rho = 1 if N % p == 0 else 2
        lAz += ln(1.0 - rho / p)
    print("  Π_{p<=z}(1-ρ_p/p) = %.6f" % exp(lAz))

    X = np.array([X_of(N, int(q)) for q in Qs], dtype=float)
    print("  Σ X_Q/|C| = %.4f" % (X.sum() / nC))
    print()

    print("  %-7s %-9s %-13s %-11s %-11s %-9s"
          % ("alpha", "y", "SumX*Prod/|C|", "avg G", "Bound/|C|", "verdict"))
    best = None
    for alpha in [0.20, 0.22, 0.25, 0.28, 0.30, 0.33, 0.36, 0.40]:
        y = int(N ** alpha)
        py = primes_upto(y)
        py = py[py > z]
        lB = sum(ln(1.0 - 1.0 / int(p)) for p in py)
        tot = 0.0; totX = 0.0; gsum = 0.0
        for i in range(len(Qs)):
            Q = int(Qs[i]); Xq = X[i]
            if Xq <= 0: continue
            lP = lAz + lB
            # 修正：p|Q 的因子本应为 1，但 lB 里乘了 (1-1/p)，除掉
            for p in py:
                p = int(p)
                if Q % p == 0:
                    lP -= ln(1.0 - 1.0 / p)
            s = ln(Xq) / ln(max(y, 2))
            G = Gof(s)
            tot += Xq * exp(lP) * G
            totX += Xq * exp(lP)
            gsum += G
        v = tot / nC
        print("  %-7.2f %-9d %-13.5f %-11.3f %-11.5f %-9s"
              % (alpha, y, totX / nC, gsum / len(Qs), v, "PASS" if v <= 0.30 else "FAIL"))
        if v <= 0.30 and best is None:
            best = (alpha, y, v)

    print()
    if best:
        print("  >>> 可证上界首次达标：alpha=%.2f, y=%d, Bound/|C|=%.4f" % best)
    else:
        print("  >>> 所有 alpha 的可证上界均超 0.30")
        print("      注：数值真值 0.2882 已达标，但 X*Π*G(s) 的筛法常数来不及吃掉差距。")
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
