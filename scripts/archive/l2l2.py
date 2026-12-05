# l2l2.py —— 决定性检验：L²（第二矩）路线能否只用"小 Q 的 AP + 大 Q 的平凡界"
#
# 【背景】
# L¹ 路线已判死：Σ_Q A_Q ≤ Σ_{Q≤N^θ} E_Q + Σ_{Q>N^θ} F_Q 需要 θ ≈ 0.623（超过 SOTA 0.60）。
# 原因：大 Q 的区间太短（X_Q < z²），任何筛都失效，只能用 π-精确界 ΣX·0.117 ≈ 0.48|C|。
#
# 【L² 路线】
# P-BR*:  Σ_Q (A_Q − E_Q)² ≤ γ Σ_Q E_Q,  需要 γ ≤ γ*_max = (0.30|C| − ΣE)²/(#Q·ΣE)
# 这次大 Q 的贡献是 D_Q² ≤ E_Q²，而 E_Q² ~ (|C|/Q)² 衰减极快。
# 判据：  [ AP 部分: Σ_{Q≤N^θ} D_Q² ]  +  [ 尾部: Σ_{Q>N^θ} E_Q² ]  ≟  ≤ γ*_max ΣE
# AP 部分保守取 0（完全忽略），就看尾部平凡界够不够。
#
# 用法: python l2l2.py 8 [9]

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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, mv=mv, Cm=Cm,
                As=As, Bs=Bs, Qs=As * Bs)

def run(N):
    d = setup(N)
    N_, z, nC, Qs = d['N'], d['z'], d['nC'], d['Qs']
    lN = log(N_)
    E = nC / Qs.astype(float)
    A = np.zeros(len(Qs), dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((d['LO'] + Q - 1) // Q) * Q
        if st <= d['HI']: A[i] = int(d['Cm'][st - d['LO']::Q].sum())
    D = A - E
    sE = E.sum(); sD2 = float((D * D).sum()); sE2 = float((E * E).sum())
    mx = float(np.abs(D).max())
    gmax = (0.30 * nC - sE) ** 2 / (len(Qs) * sE)

    print("=" * 100)
    print("N=%.0e z=%d |C|=%d #Q=%d  Qmax=N^%.4f"
          % (N_, z, nC, len(Qs), log(int(Qs[-1])) / lN))
    print("  ΣA/|C|=%.6f  ΣE/|C|=%.6f  D=|ΣA−ΣE|/|C|=%.6f"
          % (A.sum() / nC, sE / nC, abs(A.sum() - sE) / nC))
    print("  γ = ΣD²/ΣE = %.4f     γ*_max = %.2f     余量 %.2f 倍"
          % (sD2 / sE, gmax, gmax / (sD2 / sE)))
    print("  ΣE²/|C| = %.4f   max|D_Q| = %.1f" % (sE2 / nC, mx))
    print()

    print("  【L² 判据】尾部（Q>N^θ）只用平凡界 D²≤E²，头部 AP 完全忽略（取 0）")
    print("  %-8s %-8s %-13s %-13s %-12s %s" %
          ("θ", "#尾", "ΣE²(尾)/|C|", "允许/|C|", "余量", "判定"))
    for th in [0.50, 0.55, 0.5714, 0.60, 0.625, 0.65]:
        m = Qs > N_ ** th
        tail = float((E[m] ** 2).sum()) / nC
        allow = gmax * sE / nC          # γ*_max·ΣE/|C|，注意 γ*_max 已由 sE 定义
        print("  %-8.4f %-8d %-13.6f %-13.6f %-12s %s"
              % (th, int(m.sum()), tail, allow,
                 ("%.1f 倍" % (allow / tail)) if tail > 0 else "∞",
                 "PASS（连 AP 都不用）" if tail <= allow else
                 "需 AP 提供 %.4f" % (tail - allow)))
    print()
    print("  说明：allowed = γ*_max·ΣE/|C| = (0.30|C|−ΣE)²/(#Q·ΣE)/|C| · ΣE/|C|")
    print("        实际 = (0.30|C|−ΣE)²/(#Q·|C|)")
    print()
    m = Qs > N_ ** 0.60
    print("  θ=0.60 尾部细节：%d 个 Q，ΣE(尾)/|C|=%.6f，ΣE²(尾)/|C|=%.6f"
          % (int(m.sum()), E[m].sum() / nC, float((E[m] ** 2).sum()) / nC))
    print("                  ΣD²(尾)/|C|=%.6f，Σ|D|(尾)/|C|=%.6f"
          % (float((D[m] ** 2).sum()) / nC, float(np.abs(D[m]).sum()) / nC))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
