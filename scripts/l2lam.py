# -*- coding: utf-8 -*-
"""
l2lam.py   诊断：谁让 A_Q/E_Q 超过 1.5？有没有可解释的局部因子？

背景：
  L2 链路需要 max_Q A_Q/E_Q <= 1.5353（1e8），实测 2.4133，差 57%。
  但 A/E 分布是：71% 的 sumE^2 落在 A/E in [1.0,1.5)，只有 18 个 Q 超过 2.0。
  若那些超标的 Q 有可解释的局部因子（例如 Q 的素因子与 N 的关系），
  就有机会把"经验 λ"换成"可证的局部因子修正"。

输出：
  (1) 按 E^2 降序的前 30 个 Q：Q、a、b、A、E、A/E、局部因子候选
  (2) 按 A/E 降序的前 20 个 Q：同上
  (3) 检验修正主项 E'_Q = E_Q * f_Q 后，max A/E' 与 sumE'^2 的变化
      f_Q 候选：
        f1 = prod_{r|Q} (1-1/r)^{-1}          （即 Q/phi(Q)）
        f2 = prod_{r|Q, r∤N} (1-1/r)^{-1}
        f3 = 1 + 1/a + 1/b
  (4) A/E 与 log10(Q) 的分箱均值（看是否系统性趋势）

用法: python l2lam.py 8
"""
import sys
import numpy as np
from math import isqrt


def sieve_bool(n):
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    n = int(n)
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool)
    rghv[0] = False
    for p in primes_upto(z):
        rghv[int(p)::int(p)] = False
    mv = np.arange(LO, HI + 1, dtype=np.int64)
    Cm = rghv[mv] & isp[N - mv]
    nC = int(Cm.sum())

    Y = int((2 * N / 3) ** (1 / 3)) + 1
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    pairs = []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            pairs.append((a, int(b), a * int(b)))
    pairs.sort(key=lambda t: t[2])
    Qs = np.array([t[2] for t in pairs], dtype=np.int64)
    As = np.array([t[0] for t in pairs], dtype=np.int64)
    Bs = np.array([t[1] for t in pairs], dtype=np.int64)

    A = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        st = Q * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
    E = nC / Qs.astype(float)
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, A=A, E=E, LO=LO, HI=HI)


def locfac(Q, N):
    """返回 (Q/phi(Q), prod_{r|Q,r∤N} (1-1/r)^{-1})"""
    q = int(Q)
    f_all = 1.0
    f_nN = 1.0
    n = q
    d = 2
    while d * d <= n:
        if n % d == 0:
            f_all *= (1.0 - 1.0 / d) ** -1
            if N % d != 0:
                f_nN *= (1.0 - 1.0 / d) ** -1
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f_all *= (1.0 - 1.0 / n) ** -1
        if N % n != 0:
            f_nN *= (1.0 - 1.0 / n) ** -1
    return f_all, f_nN


def run(N):
    d = setup(N)
    nC, Qs, As, Bs, A, E = d["nC"], d["Qs"], d["As"], d["Bs"], d["A"], d["E"]
    ratio = A / E
    sE2 = (E * E).sum()
    Allowed = (0.30 * nC - E.sum()) ** 2 / len(Qs)

    print("=" * 100)
    print("N=%.0e  |C|=%d  #Q=%d  z=%d" % (N, nC, len(Qs), d["z"]))
    print("  sumE/|C|=%.6f  sumE^2/|C|=%.4f  sumA/|C|=%.6f"
          % (E.sum() / nC, sE2 / nC, A.sum() / nC))
    print("  Allowed/|C|=%.6f  =>  需 max A/E <= %.4f   实测 max A/E = %.4f"
          % (Allowed / nC, 1.0 + (Allowed / sE2) ** 0.5, ratio.max()))
    print()

    print("  【1】按 E^2 降序的前 30 个 Q（这些决定 sumE^2 与预算）")
    print("   %8s %6s %6s %9s %9s %7s %8s %8s" %
          ("Q", "a", "b", "A", "E", "A/E", "Q/phi", "f_nN"))
    order = np.argsort(-(E * E))[:30]
    for i in order:
        f1, f2 = locfac(Qs[i], N)
        print("   %8d %6d %6d %9.0f %9.1f %7.3f %8.4f %8.4f"
              % (Qs[i], As[i], Bs[i], A[i], E[i], ratio[i], f1, f2))
    print()

    print("  【2】按 A/E 降序的前 20 个 Q")
    print("   %8s %6s %6s %9s %9s %7s %8s %8s" %
          ("Q", "a", "b", "A", "E", "A/E", "Q/phi", "f_nN"))
    order2 = np.argsort(-ratio)[:20]
    for i in order2:
        f1, f2 = locfac(Qs[i], N)
        print("   %8d %6d %6d %9.0f %9.1f %7.3f %8.4f %8.4f"
              % (Qs[i], As[i], Bs[i], A[i], E[i], ratio[i], f1, f2))
    print()

    print("  【3】换成修正主项后")
    cands = {
        "E (原样)": E,
        "E*Q/phi(Q)": np.array([E[i] * locfac(Qs[i], N)[0] for i in range(len(Qs))]),
        "E*f_nN": np.array([E[i] * locfac(Qs[i], N)[1] for i in range(len(Qs))]),
        "E*(1+1/a+1/b)": E * (1.0 + 1.0 / As + 1.0 / Bs),
    }
    print("   %-16s %10s %10s %10s %12s" %
          ("主项", "max A/E'", "sumE'^2/|C|", "需 λ", "判定"))
    for name, Ep in cands.items():
        r2 = A / Ep
        s2 = (Ep * Ep).sum()
        need = 1.0 + (Allowed / s2) ** 0.5
        print("   %-16s %10.4f %10.4f %10.4f %12s"
              % (name, r2.max(), s2 / nC, need,
                 "PASS" if r2.max() <= need else "FAIL 差%.1f%%" % (100 * (r2.max() / need - 1))))
    print()

    print("  【4】A/E 按 log10(Q) 分箱（看系统性趋势）")
    lg = np.log10(Qs)
    lo, hi = lg.min(), lg.max()
    nb = 10
    print("   %-16s %6s %10s %10s %10s %10s" %
          ("log10(Q) 区间", "#Q", "mean A/E", "median", "min", "max"))
    for k in range(nb):
        a0 = lo + (hi - lo) * k / nb
        a1 = lo + (hi - lo) * (k + 1) / nb
        m = (lg >= a0) & (lg < a1) if k < nb - 1 else (lg >= a0) & (lg <= a1)
        if m.sum() == 0:
            continue
        print("   [%.3f,%.3f)  %6d %10.4f %10.4f %10.4f %10.4f"
              % (a0, a1, int(m.sum()), ratio[m].mean(),
                 float(np.median(ratio[m])), ratio[m].min(), ratio[m].max()))


def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    run(10 ** e)


if __name__ == "__main__":
    main()
