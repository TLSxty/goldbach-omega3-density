# -*- coding: utf-8 -*-
r"""
l2classes3.py —— 全类损失因子的【公正版】：剔掉被强制归零的剩余类之后还剩多少损失？

【为什么必须做这一步】
l2classes.py 测出 V_Q/D_Q^2 ~ 8000（Q=1681），并拟合出损失因子 ~ Q^0.37 * 10^3.485。
这个数看起来像是「模型选错」。本脚本证明它不是模型问题，而是【真实的确定性结构】：

  N = 1e8 时 N mod 41 = 16。于是类 a ≡ 16 (mod 41) 满足 N - m ≡ 0 (mod 41)，
  而 N - m > N/3 >> 41，故 N - m 不是素数，该类的计数恒为 0。
  Q = 1681 = 41^2 时这样的类有 41 个（a ≡ 16, 57, 98, ... mod 1681）。
  贡献  41 * (|C|/Q)^2 = 41 * 295^2 = 3.57e6  —— 与实测 V_Q = 3.90e6 吻合。

所以：
  · 「全剩余类」的第二矩被【强制零类】主导，这是集合 C_N 的确定性结构，不是随机噪声；
  · 剔掉这些类之后（即只对 gcd(N-a, Q) = 1 的类求和），剩下的才是真正的算术涨落。

【定义】
  OK(a) = [gcd(N - a, Q) == 1]                  （否则 A_{Q,a} 恒为 0）
  V_all  = sum_{a<Q} (A_{Q,a} - E)^2
  V_fair = sum_{a<Q, OK(a)} (A_{Q,a} - E)^2
  V_zero = V_all - V_fair  （强制零类的贡献，应 ≈ #{a: not OK} * E^2）

【判据】
  loss_fair = V_fair / D_Q^2   —— 「若有一个只对合法类求和、且把密度归一化好的
                                  BDH 定理」，相对单类还要付几倍。
  若 loss_fair ~ Q / (合法类比例)，则仍是多项式损失，全类定理照样不够。

【用法】python l2classes3.py 8 20000
"""
import sys
import numpy as np
from math import gcd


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
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, Cl=mv[Cm])


def run(N, QLIM=20000):
    d = setup(N)
    nC, Qs, Cl = d["nC"], d["Qs"], d["Cl"]
    idx = np.nonzero(Qs <= QLIM)[0]
    idx = idx[np.argsort(Qs[idx])]
    print("N=%d |C|=%d #Q(Q<=%d)=%d" % (N, nC, QLIM, len(idx)))

    print("\n%-8s %-9s %-9s %-9s %-11s %-11s %-10s"
          % ("Q", "#zero", "#OK", "D_Q^2", "V_all/D^2", "V_fair/D^2", "V_fair"))
    rows = []
    for i in idx:
        Q = int(Qs[i])
        hist = np.bincount(Cl % Q, minlength=Q).astype(float)
        E = nC / float(Q)
        dev = hist - E
        D = hist[0] - E
        as_ = np.arange(Q)
        ok = np.array([gcd(int(N - a), Q) == 1 for a in as_], bool)
        V_all = float((dev ** 2).sum())
        V_fair = float((dev[ok] ** 2).sum())
        rows.append((Q, int((~ok).sum()), int(ok.sum()), D * D, V_all, V_fair))
        if Q <= 4000 or Q in (9991, 1681):
            print("%-8d %-9d %-9d %-9.1f %-11.1f %-11.1f %-10.1f"
                  % (Q, int((~ok).sum()), int(ok.sum()), D * D,
                     V_all / max(D * D, 1e-12), V_fair / max(D * D, 1e-12), V_fair))
    R = np.array(rows, float)
    Q_, nz, nok, D2, Vall, Vfair = (R[:, j] for j in range(6))
    print("\n--- 汇总（%d 个模数，Q <= %d）---" % (len(Q_), QLIM))
    print("sum D^2        = %.1f" % D2.sum())
    print("sum V_all      = %.1f   -> 全类损失 %.2f" % (Vall.sum(), Vall.sum() / D2.sum()))
    print("sum V_fair     = %.1f   -> 公正损失 %.2f" % (Vfair.sum(), Vfair.sum() / D2.sum()))
    print("强制零类占比   = %.3f%%（平均）" % (100 * nz.sum() / (nz.sum() + nok.sum())))
    # 公正损失与 Q 的关系
    g = Vfair > 0
    cf = np.polyfit(np.log10(Q_[g]), np.log10(Vfair[g] / (D2[g] + 1e-30)), 1)
    print("拟合 log10(V_fair/D^2) = %.3f * log10(Q) + %.3f" % (cf[0], cf[1]))
    print("\n判据：若公正损失的斜率 ~1，说明「只对合法类求和」的 BDH 定理仍付 ~Q 倍，")
    print("      即单类第二矩本质上比全类第二矩强 Q 倍，任何全类型定理都不够。")


if __name__ == "__main__":
    run(10 ** int(sys.argv[1] if len(sys.argv) > 1 else 8),
        int(sys.argv[2]) if len(sys.argv) > 2 else 20000)
