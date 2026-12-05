# -*- coding: utf-8 -*-
r"""
l2classes2.py —— 全剩余类损失因子：小 Q 快速诊断 + 分档

【为什么另写一个】
l2classes.py 在 1e8、theta<=0.65 上要枚举 4743 个模数的全部剩余类，
其中 Q 最大 162373，单次 bincount 就要 162373 个桶，总代价 ~ sum Q ~ 1e8 量级，很慢。
本脚本只做两件事：

  ① 在【小 Q】上精确测「全类 / 单类」损失因子，并检查它是否随 Q 有系统规律
     （若损失因子 ~ Q，则  sum_Q V_Q ~ sum_Q Q * D_Q^2，量级完全不同）；
  ② 给出分档表，让读者判断「全类 BDH 定理」到底能不能用。

【定义（同 l2classes.py）】
    A_{Q,a} = #{ m in C_N : m ≡ a mod Q } ,  E_Q = |C_N|/Q ,  D_Q = A_{Q,0} - E_Q
    V_Q     = sum_{a<Q} (A_{Q,a} - E_Q)^2   >=   D_Q^2

【用法】 python l2classes2.py 8 20000
        （第二个参数是 Q 的上限，默认 20000）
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
    return dict(N=N, z=z, nC=nC, Qs=Qs, As=As, Bs=Bs, Cl=mv[Cm])


def run(N, QLIM=20000):
    d = setup(N)
    nC, Qs, Cl = d["nC"], d["Qs"], d["Cl"]
    idx = np.nonzero(Qs <= QLIM)[0]
    idx = idx[np.argsort(Qs[idx])]
    print("N=%d |C|=%d  #Q(Q<=%d)=%d  Qmax(取到)=%d"
          % (N, nC, QLIM, len(idx), int(Qs[idx].max())))
    print("\n%-8s %-6s %-9s %-9s %-11s %-11s" %
          ("Q", "a,b", "D_Q", "D_Q^2", "V_Q", "V_Q/D_Q^2"))
    rows = []
    for i in idx:
        Q = int(Qs[i])
        hist = np.bincount(Cl % Q, minlength=Q).astype(float)
        E = nC / float(Q)
        D = hist[0] - E
        V = float(((hist - E) ** 2).sum())
        rows.append((Q, int(d["As"][i]), int(d["Bs"][i]), D, V))
        if Q <= 4000:
            print("%-8d %-6s %-9.2f %-9.2f %-11.1f %-11.2f"
                  % (Q, "%d,%d" % (int(d["As"][i]), int(d["Bs"][i])),
                     D, D * D, V, V / max(D * D, 1e-12)))
    R = np.array([[r[0], r[3], r[4]] for r in rows])
    Q_, D_, V_ = R[:, 0], R[:, 1], R[:, 2]
    totD2, totV = float((D_ ** 2).sum()), float(V_.sum())
    print("\n--- 汇总（Q <= %d，共 %d 个模数）---" % (QLIM, len(Q_)))
    print("sum D^2 = %.1f   sum V = %.1f   损失因子 = %.2f"
          % (totD2, totV, totV / totD2))
    # 分档：按 Q 的对数等分
    lo, hi = np.log10(Q_.min()), np.log10(Q_.max())
    edges = np.linspace(lo, hi, 9)
    print("\n%-22s %-6s %-11s %-11s %-10s" %
          ("Q 区间", "#Q", "sum D^2", "sum V", "损失因子"))
    for k in range(len(edges) - 1):
        m = (np.log10(Q_) >= edges[k]) & (np.log10(Q_) <= edges[k + 1])
        if not m.any():
            continue
        print("%-22s %-6d %-11.1f %-11.1f %-10.2f"
              % ("[%.0f, %.0f]" % (10 ** edges[k], 10 ** edges[k + 1]),
                 int(m.sum()), float((D_[m] ** 2).sum()), float(V_[m].sum()),
                 float(V_[m].sum()) / max(float((D_[m] ** 2).sum()), 1e-12)))
    # 关键：损失因子与 Q 的关系
    good = V_ > 0
    cf = np.polyfit(np.log10(Q_[good]), np.log10(V_[good] / (D_[good] ** 2 + 1e-30)), 1)
    print("\n拟合 log10(V_Q/D_Q^2) = %.3f * log10(Q) + %.3f" % (cf[0], cf[1]))
    print("  若斜率 ~1，则 sum_Q V_Q ~ sum_Q Q*D_Q^2，与 sum D_Q^2 量级完全不同；")
    print("  若斜率 ~0，则损失因子是常数，量级只差一个常数倍。")


if __name__ == "__main__":
    run(10 ** int(sys.argv[1] if len(sys.argv) > 1 else 8),
        int(sys.argv[2]) if len(sys.argv) > 2 else 20000)
