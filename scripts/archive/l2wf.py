# l2wf.py —— 检查 well-factorable 条件的两种解读对账本的影响
#
# 背景：BFI / Maynard Thm A 的 well-factorable 水平 4/7。我们的模数集 S = {ab : z<a<=b}。
# 对 q = ab (a<=b) 取分解 d=a, r=b，则 d = a <= sqrt(q)。
#   【解读一(严)】要求「两个因子都 <= N^mu 且 q <= N^{2mu}」—— l2req4.py 用的口径
#   【解读二(宽)】只要求「小因子 <= N^{2/7}」，即 sqrt(q) <= N^{2/7}  <=>  q <= N^{4/7}
# 两者对 q<=N^{4/7} 的集合差别很大：解读一还要求 b<=N^{2/7}。
#
# 本脚本对三种 flex 定义各算一遍 L^1 账本：
#   bound = Σ_{Q∈flex} E_Q + Σ_{Q∉flex} F_Q(u_Q)      (用 BEST 型上界)
# 并与 0.30|C| 比较。
#
# 用法: python l2wf.py 8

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

def counts(d):
    N_, LO, HI, nC, Qs = d['N'], d['LO'], d['HI'], d['nC'], d['Qs']
    nQ = len(Qs)
    A = np.zeros(nQ, dtype=np.int64)
    for i, Q in enumerate(Qs):
        Q = int(Q)
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: A[i] = int(d['Cm'][st - LO::Q].sum())
    return A, nC / Qs.astype(float)

def main(N):
    d = setup(N)
    N_, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    nQ = len(Qs); lN = log(N_)
    A, E = counts(d)
    sE = E.sum()
    print("=" * 100)
    print("N=%.0e z=%d |C|=%d #Q=%d ΣE/|C|=%.6f ΣA/|C|=%.6f"
          % (N_, z, nC, nQ, sE / nC, A.sum() / nC))

    # 三种 flex
    defs = {}
    th = 4.0 / 7.0
    defs['宽: Q<=N^(4/7)'] = (Qs.astype(float) <= N_ ** th)
    mu = 2.0 / 7.0
    defs['严: Q<=N^(4/7) 且 b<=N^(2/7)'] = ((Qs.astype(float) <= N_ ** th) & (Bs.astype(float) <= N_ ** mu))
    defs['BV: Q<=N^(1/2)'] = (Qs.astype(float) <= N_ ** 0.5)
    defs['5/8(宽): Q<=N^(5/8)'] = (Qs.astype(float) <= N_ ** 0.625)
    defs['3/5(宽): Q<=N^(5/8→0.6)'] = (Qs.astype(float) <= N_ ** 0.6)

    # 免费尾界：粗略用 E_Q * (某个倍数) 会失真，这里直接用「精确免费上界」
    # F_Q(y) 用 y = N^0.35 做一次近似（数值上界是可信的：它是精确计数）
    # 为避免重实现筛法，这里改用「A_Q 真值」作参照，只看 flex 覆盖的主项占比。
    print()
    print("  %-34s %-8s %-14s %-14s %-12s" % ("flex 定义", "#flex", "ΣE_flex/|C|", "ΣA_flex/|C|", "尾E/|C|"))
    for k, m in defs.items():
        print("  %-34s %-8d %-14.6f %-14.6f %-12.6f"
              % (k, int(m.sum()), E[m].sum() / nC, A[m].sum() / nC, E[~m].sum() / nC))
    print()
    print("  说明：L^1 账本是 ΣE_flex + Σ_尾(免费上界)；免费上界 >= ΣA_尾，")
    print("        故 ΣA_尾/|C| 是尾项的下限参照。真正可达判据需乘上免费界的超额倍数。")

if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        main(10 ** int(a))
