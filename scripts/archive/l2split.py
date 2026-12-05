# l2split.py —— 把模数集在 Q0 = N^{1/2} 处劈开：BV 能管的与管不了的
#
# 背景（本脚本要回答的真问题）：
#   A_Q = #{m in C_N : Q | m} = #{p : p ≡ N mod Q, N-p z-粗糙}，
#   所以 P-BR* 本质上是一个"素数在 AP 中的第二矩"陈述。
#   已知最强工具 Bombieri–Vinogradov: 水平 N^{1/2}（逐 Q 的均方）。
#   而本问题的 Q 最大到 (2N/3)^{2/3} ~ N^{2/3}。
#
# 本脚本给出三个数：
#   (1) Q <= N^{1/2} 与 Q > N^{1/2} 各占主项 ΣE 的多少；
#   (2) 两段的实测偏差 ΣD 与 Σ|D|；
#   (3) 若大 Q 段完全"无控制"（只靠平凡界），会吃掉多少预算。
#
# 关键判据：全题只需要 ΣA <= 0.30|C|，而 ΣE = 0.158|C|、
#   ΣA 真值 = 0.1576|C|。所以允许的"偏差"是 0.142|C|，即主项的 90%。
#   这不是"平方根抵消"级别的要求，是"不要翻倍"级别的要求 —— 但平凡界仍远远不够。
#
# 用法：python l2split.py 8

import numpy as np
import sys
from math import isqrt

ALLOW = 0.30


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


def run(N):
    N = int(N)
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    base = N - LO
    sp = primes_upto(isqrt(HI) + 1)
    C = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    nC = int(C.sum())
    Nf = bigfac(N, z)

    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Q0 = int(N ** 0.5)

    rows = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            cnt = int(C[st::Q].sum()) if st < LEN else 0
            if (a in Nf) or (b in Nf):
                cnt = 0
                e = 0.0
            else:
                e = nC / float(Q)
            rows.append((Q, cnt, e, a, b))

    Q = np.array([r[0] for r in rows], dtype=np.float64)
    A = np.array([r[1] for r in rows], dtype=np.float64)
    E = np.array([r[2] for r in rows], dtype=np.float64)
    D = A - E
    lo = Q <= Q0

    def blk(m, name):
        n = int(m.sum())
        sA, sE = A[m].sum(), E[m].sum()
        sD = D[m].sum()
        sDabs = np.abs(D[m]).sum()
        sD2 = (D[m] ** 2).sum()
        G = sD2 / sE if sE > 0 else float("nan")
        print("  %-22s #Q=%-7d  ΣE/|C|=%-9.6f  ΣA/|C|=%-9.6f  "
              "ΣD/|C|=%+.6f  Σ|D|/|C|=%-9.6f  Γ=%-8.4f"
              % (name, n, sE / nC, sA / nC, sD / nC, sDabs / nC, G))
        # 平凡界：A_Q <= (HI-LO+1)/Q + 1
        triv = float(((LEN / Q[m]) + 1.0).sum())
        print("       %-18s 平凡界 ΣA <= %.3e = %.2f|C| ；实测 %.2f|C|"
              % ("", triv, triv / nC, sA / nC))
        # 筛法上界：A_Q <= C2 * E_Q * (对数修正)
        return dict(n=n, sE=sE / nC, sA=sA / nC, sD=sD / nC,
                    sDabs=sDabs / nC, sD2=sD2 / nC ** 2, G=G, triv=triv / nC)

    print("=" * 118)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Q0=N^{1/2}=%d  Qmax=%d=N^{%.3f}"
          % (N, z, nC, len(Q), Q0, int(Q.max()), np.log10(Q.max()) / np.log10(N)))
    print()
    small = blk(lo, "Q <= N^1/2 (BV 覆盖)")
    big = blk(~lo, "Q >  N^1/2 (BV 之外)")
    tot = blk(np.ones(len(Q), dtype=bool), "合计")
    print()
    print("  份额：主项 小Q %.1f%% / 大Q %.1f%% ；偏差 Σ|D| 小Q %.1f%% / 大Q %.1f%%"
          % (100 * small["sE"] / tot["sE"], 100 * big["sE"] / tot["sE"],
             100 * small["sDabs"] / tot["sDabs"], 100 * big["sDabs"] / tot["sDabs"]))
    print()
    print("  预算视角（以 |C| 为单位）：")
    print("    ΣA 真值            = %.6f" % tot["sA"])
    print("    门槛 0.30          = %.6f" % ALLOW)
    print("    允许的 ΣD 上界      = %.6f  (= 主项的 %.1f%%)"
          % (ALLOW - tot["sE"], 100 * (ALLOW - tot["sE"]) / tot["sE"]))
    print("    实测 ΣD            = %+.6f" % tot["sD"])
    print("    ⟹ 只要证明 Σ_Q D_Q <= %.4f|C| 即可，无需平方根抵消。"
          % (ALLOW - tot["sE"]))
    print()
    print("  若只对大 Q 段用『乘性常数 c』的界 Σ|D| <= c·ΣE：")
    for c in (0.25, 0.5, 1.0, 2.0):
        need_small = ALLOW - tot["sE"] - c * big["sE"]
        print("    c = %-5.2f ⟹ 小 Q 段须满足 ΣD <= %+.6f|C|（%s）"
              % (c, need_small,
                 "可行" if need_small > small["sD"] else "不可行"))
    print()
    return


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        run(10 ** e)
