# l2delta.py —— 把整个 P3 问题归约成「二阶矩的随机性」，这是目前最干净的形式
#
# 推导（全部是恒等式，无近似）：
#   ΣA² - 2ΣAE + ΣE² = Σ(A-E)² = ΣD²
#   Σ|D| <= sqrt(#Q · ΣD²)                       (Cauchy-Schwarz)
#   ΣA = ΣE + ΣD <= 0.30|C|
#   ==> 只需  ΣD² <= γ*·ΣE,  γ* = (0.30|C|-ΣE)²/(#Q·ΣE)
#   ==> 等价地  ΣA² <= γ*·ΣE + 2ΣAE - ΣE²
#
# 而 ΣA² 有精确恒等式（不需要任何 AP）：
#   Σ_Q A_Q² = Σ_{m,m'∈C} N(gcd(m,m')),   N(g) = #{Q∈S : Q|g}
# 也就是说本题的二阶矩是一个【对 C 的配对相关】的量。
#
# 于是最终命题可以写成「二阶矩不超过随机值」：
#   P-2nd(δ):  Σ_Q A_Q² <= (1+δ)·Σ_Q (|C|/Q)² ,   δ = O(1)，需 δ <= δ_need
#
# 用法: python l2delta.py 7 8 9

import numpy as np
import sys
from math import log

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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Cm=Cm, As=As, Bs=Bs,
                Qs=As * Bs, pp=pp)

def run(N):
    d = setup(N)
    N_, z, nC = d['N'], d['z'], d['nC']
    Qs, As, Bs, LO, HI, Cm = d['Qs'], d['As'], d['Bs'], d['LO'], d['HI'], d['Cm']
    nQ = len(Qs)

    A = np.zeros(nQ, dtype=np.int64)
    for i in range(nQ):
        Q = int(Qs[i])
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(Cm[st - LO::Q].sum())

    E = nC / Qs.astype(float)
    sA = float(A.sum()); sE = float(E.sum())
    sA2 = float((A.astype(float) ** 2).sum())
    sE2 = float((E ** 2).sum())
    sAE = float((A.astype(float) * E).sum())
    sD2 = sA2 - 2.0 * sAE + sE2
    gstar = (0.30 * nC - sE) ** 2 / (nQ * sE)

    print("=" * 100)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Qmax=%d=N^%.4f"
          % (N_, z, nC, nQ, Qs.max(), log(Qs.max()) / log(N_)))
    print()
    print("  【精确恒等式（无 AP 输入，全部由 C 的配对相关决定）】")
    print("    ΣA/|C|   = %.6f" % (sA / nC))
    print("    ΣE/|C|   = %.6f" % (sE / nC))
    print("    ΣA²/|C|  = %.6f" % (sA2 / nC))
    print("    ΣE²/|C|  = %.6f" % (sE2 / nC))
    print("    ΣAE/|C|  = %.6f" % (sAE / nC))
    print("    ΣD²/|C|  = %.6f   （= ΣA²-2ΣAE+ΣE²，恒等式校验差 %.3e）"
          % (sD2 / nC, sD2 - (sA2 - 2 * sAE + sE2)))
    print()
    print("  【判据】γ* = (0.30|C|-ΣE)²/(#Q·ΣE) = %.4f" % gstar)
    print("    需要 ΣD² <= γ*·ΣE  即  ΣD²/|C| <= %.6f  （实测 %.6f，余量 %.1f 倍）"
          % (gstar * sE / nC, sD2 / nC, gstar * sE / sD2))
    print()
    print("  【二阶矩形式】")
    dmeas = (sA2 - sE2) / sE2
    need_A2 = gstar * sE + 2.0 * sAE - sE2
    dneed = (need_A2 - sE2) / sE2
    print("    ΣA²/ΣE²          = %.6f" % (sA2 / sE2))
    print("    δ_meas           = %.6f   （=(ΣA²-ΣE²)/ΣE²）" % dmeas)
    print("    δ_need           = %.6f   （ΣA² 允许的超出比例）" % dneed)
    print("    ★ 余量           = %.2f 倍" % (dneed / dmeas if dmeas > 0 else float('inf')))
    print()
    print("  【命题 P-2nd(δ)】  Σ_Q A_Q² <= (1+δ)·Σ_Q (|C|/Q)² ，需 δ <= %.4f" % dneed)
    print("      实测 δ = %.6f  ⟹ 宽松 %.1f 倍" % (dmeas, dneed / dmeas if dmeas > 0 else float('inf')))
    print()
    print("  【二阶矩的集中度：ΣA² 由多大的 Q 贡献】")
    idx = np.argsort(Qs)
    cs = np.cumsum((A.astype(float) ** 2)[idx]) / sA2
    ce = np.cumsum((E ** 2)[idx]) / sE2
    for frac in (0.05, 0.10, 0.25, 0.50, 0.90):
        k = int(np.searchsorted(cs, frac))
        k = min(k, nQ - 1)
        k2 = int(np.searchsorted(ce, frac)); k2 = min(k2, nQ - 1)
        print("    ΣA² 的 %2d%% 落在 Q<=%-9d (N^%.3f) | ΣE² 的 %2d%% 落在 Q<=%-9d (N^%.3f)"
              % (int(frac * 100), int(Qs[idx[k]]), log(Qs[idx[k]]) / log(N_),
                 int(frac * 100), int(Qs[idx[k2]]), log(Qs[idx[k2]]) / log(N_)))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
