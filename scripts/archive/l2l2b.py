# l2l2b.py —— 精算 L² 路线的临界 theta 与多尺度稳健性
#
# 判据（P-BR* 的 L² 形式，头部 AP 完全忽略取 0，最保守）：
#     Tail(θ) := Σ_{Q>N^θ} E_Q²   ≤   Allowed := (0.30|C| − ΣE)²/(#Q·|C|) · |C|
# 即  Tail(θ)/|C| ≤ (0.30 − ΣE/|C|)²/(#Q)
#
# 若 Tail(θ*) = Allowed，则 θ* 是"只需 AP 覆盖到 N^θ* 就够了"的水平（且头部用量忽略）。
# 已知：BV = 1/2, BFI = 4/7 = 0.5714, Maynard = 3/5 = 0.60, Pascadi = 5/8 = 0.625
#
# 用法: python l2l2b.py 7 8 9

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
    nQ = len(Qs)
    lN = log(N_)
    E = nC / Qs.astype(float)
    A = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((d['LO'] + Q - 1) // Q) * Q
        if st <= d['HI']: A[i] = int(d['Cm'][st - d['LO']::Q].sum())
    D = A - E
    sE = E.sum(); sE2 = float((E * E).sum()); sD2 = float((D * D).sum())
    sA = int(A.sum())

    print("=" * 100)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=N^%.4f" % (N_, z, nC, nQ, log(int(Qs[-1])) / lN))
    print("  ΣA/|C|=%.6f ΣE/|C|=%.6f" % (sA / nC, sE / nC))
    print("  γ=ΣD²/ΣE=%.4f   ΣD²/|C|=%.6f   ΣE²/|C|=%.4f" % (sD2 / sE, sD2 / nC, sE2 / nC))
    allowed = (0.30 * nC - sE) ** 2 / (nQ * nC)
    print("  Allowed(L²)= (0.30|C|−ΣE)²/(#Q·|C|) = %.6f" % allowed)
    print()

    # --- 临界 theta：Tail(θ)/|C| = allowed ---
    print("  【临界 θ*：Tail(θ*)=Allowed（头部 AP 用量完全忽略）】")
    print("  %-8s %-10s %-14s %-12s %s" % ("θ", "#尾", "Tail/|C|", "Tail/Allowed", "判定"))
    prev = None
    for th in [0.45, 0.48, 0.50, 0.51, 0.52, 0.53, 0.54, 0.55, 0.5714, 0.60, 0.625]:
        m = Qs > N_ ** th
        tail = float((E[m] ** 2).sum()) / nC
        r = tail / allowed
        print("  %-8.4f %-10d %-14.6f %-12.4f %s"
              % (th, int(m.sum()), tail, r, "PASS" if r <= 1 else "FAIL(超 %.1f%%)" % ((r - 1) * 100)))
        if prev is not None and prev[1] > 1.0 >= r:
            # 线性插值
            th0, r0 = prev
            ths = th0 + (r0 - 1.0) / (r0 - r) * (th - th0)
            print("        ⟹ θ* ≈ %.4f  （BV=0.5, BFI=0.5714, Maynard=0.6, Pascadi=0.625）" % ths)
        prev = (th, r)
    print()

    # --- 尾部平凡界 D²≤E² 的真实性检验 ---
    print("  【尾部 D²≤E² 是否成立（逐 Q 检查）】")
    print("  %-8s %-8s %-14s %-14s %-12s %s"
          % ("θ", "#尾", "ΣD²(尾)/|C|", "ΣE²(尾)/|C|", "D²/E²", "违反(E²<D²)个数"))
    for th in [0.50, 0.55, 0.5714, 0.60, 0.625]:
        m = Qs > N_ ** th
        td = float((D[m] ** 2).sum()) / nC
        te = float((E[m] ** 2).sum()) / nC
        viol = int(np.sum(D[m] ** 2 > E[m] ** 2 + 1e-9))
        print("  %-8.4f %-8d %-14.6f %-14.6f %-12.4f %d"
              % (th, int(m.sum()), td, te, td / te if te > 0 else 0, viol))
    print()

    # --- 头部实测占比（说明头部离允许值有多远）---
    print("  【头部实测（若真有第二矩定理，需证 ≤ Allowed − Tail）】")
    for th in [0.55, 0.5714, 0.60]:
        m = Qs <= N_ ** th
        hd = float((D[m] ** 2).sum()) / nC
        tail = float((E[~m] ** 2).sum()) / nC
        print("  θ=%.4f: ΣD²(头)/|C|=%.6f, Tail/|C|=%.6f, 合计 %.6f, Allowed %.6f, 余量 %.1f 倍"
              % (th, hd, tail, hd + tail, allowed, (allowed - hd - tail) / allowed if allowed else 0))
    print()
    print("  注：'余量'列为 (Allowed−实测)/Allowed，>0 表示还有空间。")
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
