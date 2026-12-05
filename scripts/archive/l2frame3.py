# l2frame3.py —— 把 a-层漂移拆成「乘性偏置」+「残差」
#
# 上一支脚本（l2frame2.py）发现：
#   层和 S_a = sum_b D_ab 的离散度 Gamma_A = sum S_a^2 / sum E
#   在 1e7 / 1e8 / 1e9 分别是 1.42 / 2.46 / 15.95，远大于 Poisson 的 1。
#   而 S_a 几乎全为负（1e9 时 132 层里 69 层为负，且绝对值最大的 6 层全为负）。
#   => 层内 b 方向没有独立抵消，而是共享一个同号「漂移」。
#
# 本脚本检验这个漂移是不是「乘性」的：S_a ~= lam * E_a ？
#   若是，则拆 S_a = lam*E_a + R_a，残差 R_a 才是真正需要 L^2 控制的东西。
#   sum_a S_a = lam*sE + sum R_a，界变成
#       |sum_Q D| <= lam*sE + sqrt(#a * sum R_a^2)
#   若 lam <= 0（实测确实如此），第一项直接是负贡献（有利），
#   第二项只需控制残差离散度。
#
# 记号同前： E_a = sum_b E_ab，sE = sum_a E_a = sum_Q E_Q。

import numpy as np
import sys
from math import isqrt


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return np.nonzero(s)[0].astype(np.int64)


def build(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    Cm = np.ones(LEN, dtype=bool)
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            Cm[st::p] = False
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            Cm[st::p] = False
    return Cm, LO, z


def qlist(N, z):
    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    aa = pp[(pp > z) & (pp <= Y)]
    out = []
    for a in aa:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        lo = int(np.searchsorted(pp, a))
        hi = int(np.searchsorted(pp, Bm, side='right'))
        for b in pp[lo:hi]:
            out.append((a, int(b), a * int(b)))
    return out


def phiQ(a, b):
    return float(a * (a - 1)) if a == b else float((a - 1) * (b - 1))


def run(N):
    Cm, LO, z = build(N)
    nC = int(Cm.sum())
    qs = qlist(N, z)
    sa = {}          # a -> [S_a, E_a, n_b]
    for (a, b, Q) in qs:
        st = (-LO) % Q
        A = int(Cm[st::Q].sum()) if st < Cm.shape[0] else 0
        E = nC / phiQ(a, b)
        D = A - E
        r = sa.get(a)
        if r is None:
            sa[a] = [D, E, 1]
        else:
            r[0] += D; r[1] += E; r[2] += 1

    na = len(sa)
    S = np.array([v[0] for v in sa.values()])
    EA = np.array([v[1] for v in sa.values()])
    sE = float(EA.sum())
    sD = float(S.sum())

    # 过原点最小二乘：S ~= lam * EA
    lam = float((S * EA).sum() / (EA * EA).sum())
    R = S - lam * EA
    DispA = float((S * S).sum())
    DispR = float((R * R).sum())

    allow = 0.30 - 0.1823839212      # = 0.1176160788
    # 界： lam*sE + sqrt(na*DispR)  （lam<0 时第一项为负，安全起见按实际符号取）
    term1 = lam * sE
    term2 = (na * DispR) ** 0.5
    bound = term1 + term2
    gAmax = (allow ** 2) * nC * nC / (na * sE)
    gRmax = (allow ** 2) * nC * nC / (na * sE)     # 同形式，比较对象不同

    print("N=%d  z=%d  |C_N|=%d  #Q=%d  #a=%d"
          % (N, z, nC, len(qs), na))
    print("  sumA/|C| = %.6f   sumE/|C| = %.6f   sumD/|C| = %.6f"
          % ((sE + sD) / nC, sE / nC, sD / nC))
    print()
    print("  ---- 乘性偏置拟合 S_a ~= lam * E_a ----")
    print("    lam = %+.6f" % lam)
    print("    lam*sE/|C| = %+.6f   （这一项是负的则对我们有利）" % (term1 / nC))
    print("    Gamma_A = sum S^2/sE = %10.4f   (%d 层)" % (DispA / sE, na))
    print("    Gamma_R = sum R^2/sE = %10.4f   （残差，去掉乘性偏置后）" % (DispR / sE))
    print("    降幅 sum S^2 / sum R^2 = %.2f x" % (DispA / DispR if DispR > 0 else float('inf')))
    print()
    print("  ---- 界 ----")
    print("    lam*sE + sqrt(#a*DispR) = %+.6f + %.6f = %.6f  /|C|"
          % (term1 / nC, term2 / nC, bound / nC))
    print("    允许 = %.6f   占比 %.1f%%   余量 %.1fx"
          % (allow, 100 * (bound / nC) / allow, allow / (bound / nC) if bound > 0 else float('inf')))
    print()
    print("  ---- 若残差是纯 Poisson（Gamma_R=1）会怎样 ----")
    print("    界 = lam*sE + sqrt(#a*sE) = %.6f /|C|"
          % ((term1 + (na * sE) ** 0.5) / nC))
    print()
    print("  ---- 残差的标准化分布 R_a/sqrt(E_a) ----")
    zR = R / np.sqrt(EA)
    print("    mean %+.4f  std %.4f  min %+.2f  max %+.2f"
          % (zR.mean(), zR.std(), zR.min(), zR.max()))
    print("    分位 5%%/25%%/50%%/75%%/95%%: %+.2f %+.2f %+.2f %+.2f %+.2f"
          % tuple(np.percentile(zR, [5, 25, 50, 75, 95])))
    print()
    print("  ---- 原层和 S_a/sqrt(E_a) ----")
    zS = S / np.sqrt(EA)
    print("    mean %+.4f  std %.4f  min %+.2f  max %+.2f"
          % (zS.mean(), zS.std(), zS.min(), zS.max()))
    print()
    print("  ---- 最偏离乘性拟合的 6 个 a ----")
    order = np.argsort(-np.abs(R))
    keys = list(sa.keys())
    print("    %-6s %8s %12s %12s %10s" % ("a", "n_b", "S_a", "lam*E_a", "残差"))
    for i in order[:6]:
        print("    %-6d %8d %12.2f %12.2f %10.2f"
              % (keys[i], sa[keys[i]][2], S[i], lam * EA[i], R[i]))
    print()
    return dict(N=N, nC=nC, na=na, nQ=len(qs), sE=sE, sD=sD, lam=lam,
                DispA=DispA, DispR=DispR, bound=bound / nC, allow=allow)


if __name__ == "__main__":
    res = []
    for e in (sys.argv[1:] or ["8"]):
        res.append(run(10 ** int(e)))
        print("-" * 70)
    if len(res) > 1:
        print("=== 标度汇总 ===")
        print("%-8s %10s %12s %12s %12s" % ("N", "lam", "Gamma_A", "Gamma_R", "界/允许"))
        for r in res:
            print("%-8.0e %10.5f %12.4f %12.4f %11.3f%%"
                  % (r['N'], r['lam'], r['DispA'] / r['sE'], r['DispR'] / r['sE'],
                     100 * r['bound'] / r['allow']))
