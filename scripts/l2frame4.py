# l2frame4.py —— 检验「负偏置 = phi-vs-plain divisor 差」这一结构性解释
#
# 观察到：用 E_ab = |C|/phi(ab) 时，a-层层和 S_a 系统性偏负，
#        全局拟合 lam = sum S/ sum E ≈ -0.020 ~ -0.033。
#
# 猜想：真相是 A_ab ≈ |C|/ab（粗糙密度直接给出 1/(ab)），
#       而 1/phi(ab) = 1/(ab) * (1-1/a)^-1 (1-1/b)^-1，
#       故用 phi 口径时预期偏高，偏置 λ ≈ -(1/a + 1/b) 的平均。
#       a,b in [40,1300] => 1/a+1/b in [0.0015, 0.05]，均值约 0.02~0.03。与实测吻合。
#
# 本脚本对两个口径分别算：lam、Gamma_A、Gamma_R、最终界，并比较
#   - 若 E=|C|/ab 时 lam 接近 0，则结构性解释成立，主项应改用 1/ab。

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


def analyse(N, qs, nC, which):
    """which='phi' 或 'plain'"""
    sa = {}
    sE = sD = sD2 = sDab = 0.0
    for (a, b, Q) in qs:
        if which == 'phi':
            den = float(a * (a - 1)) if a == b else float((a - 1) * (b - 1))
        else:
            den = float(Q)
        E = nC / den
        # A 已在主程序算过并缓存，这里重算（Q 少，可接受）
        sa.setdefault(a, [0.0, 0.0, 0])
        sa[a][0] += 0.0        # 占位，稍后填
    return sa


def compute(N):
    Cm, LO, z = build(N)
    nC = int(Cm.sum())
    qs = qlist(N, z)
    # 先算 A
    recs = []
    for (a, b, Q) in qs:
        st = (-LO) % Q
        A = int(Cm[st::Q].sum()) if st < Cm.shape[0] else 0
        recs.append((a, b, Q, A))
    out = {}
    for which in ('phi', 'plain'):
        sa = {}
        sE = sD = sD2 = sDab = 0.0
        for (a, b, Q, A) in recs:
            if which == 'phi':
                den = float(a * (a - 1)) if a == b else float((a - 1) * (b - 1))
            else:
                den = float(Q)
            E = nC / den
            D = A - E
            sE += E; sD += D; sD2 += D * D; sDab += abs(D)
            r = sa.get(a)
            if r is None:
                sa[a] = [D, E, 1]
            else:
                r[0] += D; r[1] += E; r[2] += 1
        S = np.array([v[0] for v in sa.values()])
        EA = np.array([v[1] for v in sa.values()])
        na = len(sa)
        lam = float((S * EA).sum() / (EA * EA).sum())
        R = S - lam * EA
        out[which] = dict(nC=nC, na=na, nQ=len(qs), sE=sE, sD=sD, sD2=sD2,
                          sDab=sDab, lam=lam,
                          DispA=float((S * S).sum()),
                          DispR=float((R * R).sum()))
    return out


def report(N, res):
    nC = res['phi']['nC']
    allow = 0.30 - 0.1823839212
    print("N=%d  |C_N|=%d  #Q=%d  #a=%d" % (N, nC, res['phi']['nQ'], res['phi']['na']))
    print("  %-8s %10s %11s %11s %11s %11s %11s"
          % ("口径", "sumA/|C|", "sumD/|C|", "lam", "Gamma_A", "Gamma_R", "界/允许"))
    for which in ('phi', 'plain'):
        r = res[which]
        # 保守界： |lam|*sE + sqrt(#a*DispR)
        bd = (abs(r['lam']) * r['sE'] + (r['na'] * r['DispR']) ** 0.5) / nC
        print("  %-8s %10.6f %11.6f %+11.5f %11.4f %11.4f %10.2f%%"
              % (which, (r['sE'] + r['sD']) / nC, r['sD'] / nC, r['lam'],
                 r['DispA'] / r['sE'], r['DispR'] / r['sE'], 100 * bd / allow))
    print()
    print("  预测：lam_plain - lam_phi ≈ +mean(1/a+1/b) = %+.4f"
          % (res['plain']['lam'] - res['phi']['lam']))
    print()


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        report(10 ** int(e), compute(10 ** int(e)))
        print("-" * 78)
