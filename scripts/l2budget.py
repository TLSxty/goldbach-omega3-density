# l2budget.py —— 把 F(s) 筛损常数摆到桌面上：数值 vs 可证上界
#
# 【为什么需要这个脚本】
# l2ledger 给出 bound = Σ_flex E_Q + Σ_rest F_Q(y) = 0.1673（1e8），
# 但这里有一步是"假设"而不是"定理"：
#   Σ_{Q∈flex} A_Q ≈ Σ_{Q∈flex} E_Q      （flex 部分用 AP 主项）
# 严格化它需要把 C 的 z-粗糙条件展开成筛权，而展开的截断带来常数损失 F(s)。
# 同理，rest 部分的 F_Q(y) 虽是精确计数，但"对所有 N 一致成立"也要靠上界筛，
# 上界筛同样带 F(s)。
#
# 【可证上界的形式】
#   对单个 Q，c 遍历区间 I_Q（长度 X_Q），避开
#       p ≤ z        : c ≢ 0 (mod p)  且（p∤Q 时）c ≢ N/Q (mod p)
#       z < p ≤ u    : c ≢ N/Q (mod p)（p|Q 时无约束）
#   Selberg 上界筛给  F_Q(u) ≤ X_Q · Π_Q(u) · (F(s) + o(1)),  s = log X_Q / log u
#   其中 Π_Q(u) = Π_{p≤u}(1 - ρ_p/p)。
#   取 u = √X_Q（区间型序列可证的筛深上界），s = 2，F(2) = e^γ = 1.7811。
#
# 【本脚本输出】
#   1) flex/rest 两部分的 ΣE、ΣA、ΣF(u_Q) 精确值
#   2) 每个 Q 的 X·Π·1.781 与真值 F_Q(u_Q) 的比值（自检：应 >= 1）
#   3) 敏感度：bound(G_f, G_r) = G_f·Σ_flex E + G_r·Σ_rest XΠF
#      给出 PASS/FAIL 的二维边界，以及若 flex 无损时 rest 允许的 G_r*
#   4) flex 无损假设成立所需的条件（s_flex 的下界）
#
# 用法: python l2budget.py 8

import numpy as np
import sys
from math import log, exp, sqrt

EULER = 0.5772156649015329
F_at_2 = exp(EULER)          # 1.7810724...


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


def setup(N):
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
    As = np.array([a for a, b in tri], dtype=np.int64)
    Bs = np.array([b for a, b in tri], dtype=np.int64)
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, rghv=rghv, mv=mv, Cm=Cm,
                As=As, Bs=Bs, Qs=As * Bs)


def sqrtfac(Q):
    """返回 Q 的素因子列表（Q <= ~2e5，试除足够）"""
    f = []
    q = int(Q); d = 2
    while d * d <= q:
        if q % d == 0:
            f.append(d)
            while q % d == 0: q //= d
        d += 1
    if q > 1: f.append(q)
    return f


def pi_factor(d, Q, u, plist):
    """Π_Q(u) = Π_{p<=u}(1 - ρ_p/p)

    ★ 关键：p <= z 时两个剩余类可能【重合】，重合则 ρ=1 而不是 2。
        c ≢ 0 (mod p)            (c z-粗糙)
        c ≢ N/Q (mod p)          (p∤Q 时；p|Q 时 N-Qc ≡ N mod p 无约束)
      若 p | Q            -> 只剩第一个条件            ρ = 1
      若 p ∤ Q 且 p | N   -> 第二个条件就是 c ≡ 0        ρ = 1（重合）
      若 p ∤ Q 且 p ∤ N   -> 两个不同剩余类             ρ = 2
    不按此区分会让 p=2 时 (1-2/2)=0，整个乘积归零。
    """
    N, z = d['N'], d['z']
    qf = set(sqrtfac(Q))
    val = 1.0
    for p in plist:
        p = int(p)
        if p > u: break
        if p <= z:
            if p in qf:
                rho = 1
            elif N % p == 0:
                rho = 1
            else:
                rho = 2
        else:
            rho = 0 if p in qf else 1
        if rho:
            val *= (1.0 - rho / p)
    return val


def F_exact_one(d, Q, u):
    """F_Q(u) 精确计数：c 在 I_Q 内, c z-粗糙, N-Qc u-粗糙"""
    N, LO, HI, z = d['N'], d['LO'], d['HI'], d['z']
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0, 0
    X = c2 - c1 + 1
    ok = np.ones(X, dtype=bool)
    for p in primes_upto(max(z, 2)):
        p = int(p); st = (-c1) % p
        if st < X: ok[st::p] = False
        if Q % p:
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < X: ok[st::p] = False
    for p in primes_upto(int(u)):
        p = int(p)
        if p <= z: continue
        if Q % p == 0: continue
        r = (N % p) * pow(Q % p, p - 2, p) % p
        st = (r - c1) % p
        if st < X: ok[st::p] = False
    return int(ok.sum()), X


def run(N):
    d = setup(N)
    N_, z, nC, Qs, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['Bs']
    lN = log(N_)
    fBV = Qs <= N_ ** 0.5
    fBFI = Bs <= N_ ** (2.0 / 7.0)
    flex = fBV | fBFI
    rest = ~flex

    plist = [int(p) for p in primes_upto(int(max(Qs) ** 0.5) + 2)]
    E = nC / Qs.astype(float)
    A = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q); st = ((d['LO'] + Q - 1) // Q) * Q
        if st > d['HI']: continue
        A[i] = int(d['Cm'][st - d['LO']::Q].sum())

    print("=" * 96)
    print("N=%.0e z=%d |C|=%d #Q=%d (#flex=%d, #rest=%d)"
          % (N_, z, nC, len(Qs), int(flex.sum()), int(rest.sum())))
    print()

    # ---- rest 部分逐 Q 算 F_Q(u_Q), X_Q, Π_Q, 可证界 ----
    sumF_rest = 0; sumU_rest = 0.0; bad = 0; minratio = 1e9
    s_list = []
    for i in np.nonzero(rest)[0]:
        Q = int(Qs[i])
        X = (d['HI'] // Q) - ((d['LO'] + Q - 1) // Q) + 1
        if X <= 0: continue
        u = int(sqrt(X))
        Fv, _ = F_exact_one(d, Q, u)
        sumF_rest += Fv
        Pv = pi_factor(d, Q, u, plist)
        Uv = X * Pv * F_at_2
        sumU_rest += Uv
        s_list.append(log(X) / log(max(u, 2)))
        ratio = Uv / Fv if Fv else 1e9
        minratio = min(minratio, ratio)
        if ratio < 1.0: bad += 1

    sumF_flex = 0
    for i in np.nonzero(flex)[0]:
        Q = int(Qs[i])
        X = (d['HI'] // Q) - ((d['LO'] + Q - 1) // Q) + 1
        if X <= 0: continue
        Fv, _ = F_exact_one(d, Q, int(sqrt(X)))
        sumF_flex += Fv

    print("  %-10s %-10s %-13s %-13s %-13s" % ("部分", "#Q", "ΣE/|C|", "ΣA/|C|", "ΣF(u_Q)/|C|"))
    print("  %-10s %-10d %-13.6f %-13.6f %-13.6f"
          % ("flex", int(flex.sum()), E[flex].sum() / nC, A[flex].sum() / nC, sumF_flex / nC))
    print("  %-10s %-10d %-13.6f %-13.6f %-13.6f"
          % ("rest", int(rest.sum()), E[rest].sum() / nC, A[rest].sum() / nC, sumF_rest / nC))
    print("  %-10s %-10d %-13.6f %-13.6f %-13.6f"
          % ("合计", len(Qs), E.sum() / nC, A.sum() / nC, (sumF_flex + sumF_rest) / nC))
    print()
    print("  rest 的 Selberg 上界：Σ X·Π·F(2)/|C| = %.6f   （F(2)=e^γ=%.6f）"
          % (sumU_rest / nC, F_at_2))
    print("  自检 U_Q>=F_Q：违反 %d 个 / %d，最小比值 %.4f"
          % (bad, int(rest.sum()), minratio))
    print("  s = logX/logu 的范围：%.3f .. %.3f（恒 =2 当 u=√X）"
          % (min(s_list), max(s_list)))
    print()

    Eflex = E[flex].sum() / nC
    Urest = sumU_rest / nC
    print("  ---- 敏感度：bound(G_f, G_r) = G_f·%.6f + G_r·%.6f ----" % (Eflex, Urest))
    print("  %-8s" % "G_f\\G_r", end="")
    for gr in [1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]:
        print(" %-9.2f" % gr, end="")
    print()
    for gf in [1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]:
        print("  %-8.2f" % gf, end="")
        for gr in [1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0]:
            v = gf * Eflex + gr * Urest
            print(" %-9s" % ("%.3f%s" % (v, "*" if v <= 0.30 else " ")), end="")
        print()
    print("   （* = PASS）")
    print()
    # 若 flex 无损，rest 允许的最大 G_r
    gr_star = (0.30 - Eflex) / Urest if Urest else 0
    print("  ★ flex 无损时，rest 允许的最大筛损 G_r* = %.4f" % gr_star)
    print("     实测 F(2)=e^γ=%.4f  ⟹ %s" % (F_at_2, "PASS" if F_at_2 <= gr_star else "FAIL"))
    print()
    # 反过来：若 rest 用 F(2)，flex 允许多大
    gf_star = (0.30 - F_at_2 * Urest) / Eflex if Eflex else 0
    print("  ★ rest 取 F(2)=%.4f 时，flex 允许的最大筛损 G_f* = %.4f"
          % (F_at_2, gf_star))
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
