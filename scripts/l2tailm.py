# -*- coding: utf-8 -*-
"""
l2tailm.py   尾部的第二矩：真正需要证的那一块有多难

结论预告：
  用最优非对称拆分把 head 推到 BFI 的 4/7 之后，剩下的尾部（Q > N^{4/7}）
  只需要   Sigma_tail D^2  <=  Gamma_allow * Sigma_tail E
  而 Gamma_allow ~ 26，实测 Gamma_tail ~ 0.68。头寸 35-40 倍。

本脚本量化：
  (1) 每个 theta 下，最优 mu 对应的 head/tail 划分，以及
      Gamma_tail = Sigma_tail D^2 / Sigma_tail E  与  Gamma_allow
  (2) 尾部 D^2 的集中度（是不是少数 Q 贡献的）
  (3) 与「全 Q 一次算」的对比：全 Q 的 Gamma = 0.72，阈值 18.6

用法: python l2tailm.py 8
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
    As, Bs = [], []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        hi = int((2 * N / (3 * a)) ** 0.5)
        for b in pp[(pp >= a) & (pp <= hi)]:
            As.append(a)
            Bs.append(int(b))
    Qs = np.array([x * y for x, y in zip(As, Bs)], dtype=np.int64)
    order = np.argsort(Qs)
    Qs = Qs[order]
    As = np.array(As, dtype=np.int64)[order]
    Bs = np.array(Bs, dtype=np.int64)[order]
    A = np.zeros(len(Qs))
    for i, Q in enumerate(Qs):
        st = int(Q) * ((LO + Q - 1) // Q) - LO
        if st < len(Cm):
            A[i] = Cm[st::Q].sum()
    E = nC / Qs.astype(float)
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, A=A, E=E)


def run(N):
    d = setup(N)
    nC, Qs, A, E = d["nC"], d["Qs"], d["A"], d["E"]
    As, Bs = d["As"], d["Bs"]
    lg = np.log10(N)
    la = np.log10(As.astype(float)) / lg
    lb = np.log10(Bs.astype(float)) / lg

    D = A - E
    sE = E.sum()
    sE2 = (E * E).sum()
    sD2 = (D * D).sum()
    Allowed = (0.30 * nC - sE) ** 2 / len(Qs)

    print("=" * 104)
    print("N=%.0e  |C|=%d  #Q=%d  z=%d  Qmax=N^%.4f" %
          (N, nC, len(Qs), d["z"], np.log10(Qs.max()) / lg))
    print("  全 Q 一次算（不用任何 AP）：")
    print("    Sigma D^2/|C| = %.6f   Allowed/|C| = %.6f   余量 = %.2f 倍"
          % (sD2 / nC, Allowed / nC, Allowed / sD2))
    print("    Gamma = Sigma D^2/Sigma E = %.4f   允许 Gamma <= %.2f"
          % (sD2 / sE, Allowed / sE))
    print()

    thetas = [0.50, 0.525, 0.55, 4 / 7, 0.60, 5 / 8, 0.65]
    print("  【1】最优拆分下，head / tail 的第二矩账本")
    print("  %-7s %-7s %6s %10s %10s %10s %11s %10s %8s" %
          ("theta", "mu*", "#tail", "E_tail/|C|", "D2_tail/|C|",
           "Gam_tail", "Gam_allow", "余量", "判定"))
    print("  " + "-" * 96)
    for th in thetas:
        rows = []
        for mu in np.arange(0.20, th / 2 + 1e-9, 0.005):
            m = (la <= mu + 1e-9) & (lb <= th - mu + 1e-9)
            rows.append((E[m].sum(), mu, m))
        rows.sort(key=lambda t: -t[0])
        sf, mu, mstar = rows[0]
        tail = ~mstar
        if not tail.any():
            continue
        head = mstar
        d2h = (D[head] ** 2).sum() if head.any() else 0.0
        et = E[tail].sum()
        d2t = (D[tail] ** 2).sum()
        bud = Allowed - d2h
        gt = d2t / et if et > 0 else 0.0
        ga = bud / et if et > 0 else 0.0
        print("  %-7.4f %-7.3f %6d %10.4f %10.6f %10.4f %11.3f %10.2f %8s"
              % (th, mu, int(tail.sum()), et / nC, d2t / nC, gt, ga,
                 ga / gt if gt > 0 else 9e9,
                 "PASS" if gt <= ga else "FAIL"))

    print()
    print("  【2】theta=4/7 时尾部 D^2 的集中度（按 D^2 降序累计）")
    rows = []
    for mu in np.arange(0.20, 4 / 7 / 2 + 1e-9, 0.005):
        m = (la <= mu + 1e-9) & (lb <= 4 / 7 - mu + 1e-9)
        rows.append((E[m].sum(), mu, m))
    rows.sort(key=lambda t: -t[0])
    sf, mu, mstar = rows[0]
    tail = ~mstar
    dt2 = (D[tail] ** 2)
    order = np.argsort(-dt2)
    cum = np.cumsum(dt2[order])
    tot = cum[-1]
    Qtail = Qs[tail]
    print("    尾部 %d 个 Q，Sigma D^2/|C| = %.6f，mu* = %.3f"
          % (int(tail.sum()), tot / nC, mu))
    for frac in (0.5, 0.8, 0.9, 0.99):
        k = int(np.searchsorted(cum, frac * tot)) + 1
        print("      前 %-5d 个（%.2f%%）占 %.0f%% 的 D^2；其中最大 Q = %d = N^%.3f"
              % (k, 100.0 * k / tail.sum(), 100 * frac,
                 int(Qtail[order[k - 1]]),
                 np.log10(float(Qtail[order[k - 1]])) / lg))
    print("      D^2 最大的 10 个 Q：%s" % ", ".join(
        str(int(Qtail[i])) for i in order[:10]))
    print("      它们的 A/E：%s" % ", ".join(
        "%.2f" % (A[tail][i] / E[tail][i]) for i in order[:10]))

    print()
    print("  【3】尾部按 Q 分档的局部 Gamma（theta=4/7）")
    lo = float(Qs[tail].min())
    hi = float(Qs[tail].max())
    edges = np.logspace(np.log10(lo), np.log10(hi) + 1e-9, 7)
    print("     %-22s %6s %12s %12s %10s" %
          ("Q 区间", "#Q", "E/|C|", "D2/|C|", "局部Gamma"))
    for i in range(len(edges) - 1):
        m = tail & (Qs >= edges[i]) & (Qs < edges[i + 1])
        if not m.any():
            continue
        e_ = E[m].sum()
        d_ = (D[m] ** 2).sum()
        print("     %-22s %6d %12.6f %12.6f %10.4f"
              % ("[%.4g, %.4g)" % (edges[i], edges[i + 1]),
                 int(m.sum()), e_ / nC, d_ / nC, d_ / e_))


def main():
    es = [int(x) for x in sys.argv[1:]] or [8]
    for e in es:
        run(10 ** e)


if __name__ == "__main__":
    main()
