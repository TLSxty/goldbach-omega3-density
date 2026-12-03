# -*- coding: utf-8 -*-
r"""
l2head3.py —— 【修正版】L² 预算的两段核算：尾部到底需要多强的第二矩？

【上一版错在哪】
上一版把  Tail_triv = sum_tail E_Q^2  当成 sum_tail D_Q^2 的上界。这是错的：
   D_Q^2 <= E_Q^2  等价于  |A_Q - E_Q| <= E_Q  即  A_Q <= 2E_Q，
   这是【经验事实】而非定理（实测 1e8 有 11~20 个 Q 违反）。
更严重的是：即使它成立，它也不是从任何已知定理推出的——
   要证 A_Q 的上界，只能靠 Selberg（X/G），而那太松（见 l2honest.py：松 4.86 倍）。

【本版做什么】
不假装有免费的尾部界，而是直接问：**尾部需要多强的第二矩定理？**

  记  A2_tail = sum_{tail} A_Q^2 ,   AE_tail = sum_{tail} A_Q E_Q ,  E2_tail = sum_{tail} E_Q^2
  精确恒等式  sum_tail D^2 = A2_tail - 2*AE_tail + E2_tail

  判据        sum_head D^2 + sum_tail D^2 <= Allowed
  代入并把尾部写成「相对随机的偏离度」  A2_tail = (1+kappa) * E2_tail ：
      kappa_max = (Allowed - headD2 + 2*AE_tail - 2*E2_tail) / E2_tail
  （kappa = 0 表示尾部第二矩完全等于「独立均匀」的水平；kappa < 0 表示需要负偏离）

  输出 kappa_meas（实测）与 kappa_max（允许），二者之比就是余量。

【用法】python l2head3.py 8        # 8 表示 N = 1e8；mu 自动按 theta 优化
"""
import sys
import numpy as np


def sieve_bool(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def setup(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve_bool(HI)
    rghv = np.ones(HI + 1, bool); rghv[0] = False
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
        for b in pp[(pp >= a) & (pp <= int((2 * N / (3 * int(a))) ** 0.5))]:
            As.append(int(a)); Bs.append(int(b))
    As = np.array(As, dtype=np.int64); Bs = np.array(Bs, dtype=np.int64)
    Qs = As * Bs
    A = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        st = (-LO) % int(Q)
        A[i] = int(Cm[st::int(Q)].sum()) if st < len(Cm) else 0
    E = nC / Qs.astype(float)
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, A=A, E=E)


def run(N):
    d = setup(N)
    nC, Qs, As, Bs, A, E = d["nC"], d["Qs"], d["As"], d["Bs"], d["A"], d["E"]
    lg = np.log10(float(N))
    la = np.log10(As.astype(float)) / lg
    lb = np.log10(Bs.astype(float)) / lg
    sE = E.sum(); sE2 = float((E * E).sum()); sA2 = float((A * A).sum())
    sAE = float((A * E).sum()); sD2 = float(((A - E) ** 2).sum())
    Allowed = (0.30 * nC - sE) ** 2 / len(Qs)
    assert abs(sD2 - (sA2 - 2 * sAE + sE2)) < 1e-6 * max(1.0, sD2), "identity broken"

    print("N=%d z=%d |C|=%d #Q=%d Qmax=%d=N^%.4f"
          % (N, d["z"], nC, len(Qs), int(Qs.max()), np.log10(int(Qs.max())) / lg))
    print("sumE/|C|=%.6f sumE2/|C|=%.6f sumA2/|C|=%.6f sumD2/|C|=%.6f Allowed/|C|=%.6f"
          % (sE / nC, sE2 / nC, sA2 / nC, sD2 / nC, Allowed / nC))
    print("(恒等式校验通过: sumD2 = sumA2 - 2sumAE + sumE2)")

    print("\n" + "=" * 104)
    print("尾部所需第二矩强度  kappa_max  （A2_tail <= (1+kappa)*E2_tail 时整体成立）")
    print("=" * 104)
    print("%-8s %-7s %-6s %-8s %-8s %-9s %-9s %-9s %-9s %-8s"
          % ("theta", "mu*", "#tail", "headD2%", "E2tail%", "AEtail%", "A2tail%",
             "kappa_meas", "kappa_max", "余量"))
    for th in (0.50, 0.525, 0.55, 4 / 7, 0.60, 0.625, 0.65):
        # 在 [0.2, th-0.2] 上扫 mu，取使 sum_flex E 最大（等价最小尾）者
        best = None
        for mu in np.arange(0.20, th - 0.1999, 0.0025):
            flex = (la <= mu + 1e-12) & (lb <= th - mu + 1e-12)
            sf = float(E[flex].sum())
            if best is None or sf > best[0]:
                best = (sf, mu, flex)
        sf, mu, flex = best
        tail = ~flex
        hD2 = float(((A[flex] - E[flex]) ** 2).sum())
        E2t = float((E[tail] ** 2).sum())
        AEt = float((A[tail] * E[tail]).sum())
        A2t = float((A[tail] ** 2).sum())
        kap_meas = A2t / E2t - 1.0
        kap_max = (Allowed - hD2 + 2 * AEt - 2 * E2t) / E2t
        print("%-8.4f %-7.3f %-6d %-8.2f %-8.1f %-9.1f %-9.1f %+9.4f %+9.4f %-8s"
              % (th, mu, int(tail.sum()), 100 * hD2 / Allowed, 100 * E2t / Allowed,
                 100 * AEt / Allowed, 100 * A2t / Allowed,
                 kap_meas, kap_max,
                 ("PASS %.1fx" % (kap_max / kap_meas)) if (kap_meas > 0 and kap_max > 0 and kap_max > kap_meas)
                 else ("FAIL" if kap_max < kap_meas else "PASS")))
    print("\n注：kappa_meas = A2tail/E2tail - 1（实测）；kappa_max = 允许的上界。")
    print("    kappa_meas ~ 0 意味着尾部第二矩与「独立均匀」同量级；")
    print("    kappa_max < kappa_meas 则该 theta 下，即使有「随机水平」的第二矩定理也不够。")


if __name__ == "__main__":
    run(10 ** int(sys.argv[1] if len(sys.argv) > 1 else 8))
