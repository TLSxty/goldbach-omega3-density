# l2ledger.py —— 把账彻底算清：已知定理覆盖到哪 + 剩下用可证筛界
#
# ============ 口径（唯一定义，勿改） ============
#   LO = N//3+1, HI = 2N//3
#   C  = { m in [LO,HI] : m 是 z-粗糙 且 N-m 是素数 },  z = round(N^0.2)
#   |C| = 分母
#   S  = { Q = a*b : a,b 素数, z < a <= b, a*b*b < 2N/3 }
#   A_Q = #{ m in C : Q | m }                        （真值）
#   E_Q = [a∤N 且 b∤N] * |C| / Q                     （主项）
#   F_Q(y) = #{ c : Q*c in [LO,HI], c 是 z-粗糙, N-Q*c 是 y-粗糙 }
#          —— 注意：Q 的素因子都 > z，故 Q*c z-粗糙 <=> c z-粗糙，自动成立
# ============ 关键恒等式（本脚本的引擎） ============
#   Σ_{Q∈T} F_Q(y) = Σ_{m∈M(y)} d_T(m),   d_T(m) = #{Q∈T : Q|m}
#   M(y) = { m in [LO,HI] : m z-粗糙, N-m y-粗糙 }
#   证明：Q*c = m, c z-粗糙 <=> m z-粗糙；N-Q*c y-粗糙 即 N-m y-粗糙。
#         每个 (Q,m) 对唯一确定一个 c = m/Q，故按 Q 计数 = 按 m 加权计数。
#   —— 这条恒等式让「逐 Q 扫 c 区间」变成「一遍扫 m」，可上 1e10。
# ============ 上界的合法性 ============
#   A_Q <= F_Q(y) 对任意 y 成立（素数必 y-粗糙）。故
#   Σ_Q A_Q <= Σ_{Q∈flex} E_Q + Σ_{Q∉flex} A_Q
#            <= Σ_{Q∈flex} E_Q + Σ_{Q∉flex} F_Q(y)      ← 严格上界
#            =  Σ_{Q∈flex} E_Q + Σ_{m∈M(y)} d_{S∖flex}(m)
#   其中 flex 是「已知 AP 定理覆盖、可直接用主项 E_Q」的模数集合：
#       flex = { Q <= N^{1/2} }              ← Bombieri–Vinogradov，覆盖全部模数
#            ∪ { Q = a*b : b <= N^{2/7} }    ← BFI / Maynard(2020) 水平 4/7 的
#                                              well-factorable 权（a<=b<=N^{2/7}
#                                              时 Q 可写成两因子各 <= N^{2/7}）
#
# 用法：python l2ledger.py 8 9 10
#      python l2ledger.py 8 --scan     # 额外扫最优 alpha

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
    Cm = rghv[mv] & isp[N - mv]          # 值索引，不用 -N 偏移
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
    Qs = As * Bs

    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, isp=isp, rghv=rghv,
                mv=mv, As=As, Bs=Bs, Qs=Qs)


def counts(d, Qs_sub):
    """对给定 Q 子集，一遍扫 m 得 Σ_Q A_Q 与 Σ_Q E_Q（都返回整数/浮点总和的逐 Q 数组）"""
    N, LO, HI, nC = d['N'], d['LO'], d['HI'], d['nC']
    LEN = HI - LO + 1
    Cm = d['rghv'][d['mv']] & d['isp'][N - d['mv']]
    A = np.zeros(len(Qs_sub), dtype=np.int64)
    E = np.zeros(len(Qs_sub), dtype=float)
    for i, Q in enumerate(Qs_sub):
        Q = int(Q)
        # m in [LO,HI], Q|m
        st = ((LO + Q - 1) // Q) * Q
        if st > HI: continue
        k0 = st - LO
        A[i] = int(Cm[k0::Q].sum())
        E[i] = nC / Q
    return A, E


def rough_M(d, y):
    """M(y) = { m in [LO,HI] : m z-粗糙, N-m y-粗糙 } 的布尔数组（值索引 LO..HI）"""
    N, LO, HI, z = d['N'], d['LO'], d['HI'], d['z']
    LEN = HI - LO + 1
    ok = d['rghv'][d['mv']].copy()          # m z-粗糙
    # m 的倍数筛：N-m 被 p 整除 <=> m 同余 N mod p
    # ★ 必须包含 p<=z：N-m 有小素因子同样不是素数
    if y > 1:
        for p in primes_upto(int(y)):
            p = int(p)
            r = N % p
            st = ((LO - r + p - 1) // p) * p + r
            if st > HI: continue
            ok[st - LO::p] = False
    return ok


def dcount(d, Qs_sub, total_len):
    """返回 d_T(m) 数组（值索引 LO..HI），m 遍历整个区间"""
    dm = np.zeros(total_len, dtype=np.int32)
    for Q in Qs_sub:
        Q = int(Q)
        st = ((d['LO'] + Q - 1) // Q) * Q
        if st > d['HI']: continue
        dm[st - d['LO']::Q] += 1
    return dm


def run(N, scan=False):
    d = setup(N)
    N_, z, nC, Qs, As, Bs = d['N'], d['z'], d['nC'], d['Qs'], d['As'], d['Bs']
    LEN = d['HI'] - d['LO'] + 1
    lN = log(N_)

    A_all, E_all = counts(d, Qs)

    # ---- flex 集合 ----
    fBV = Qs <= N_ ** 0.5
    fBFI = Bs <= N_ ** (2.0 / 7.0)
    flex = fBV | fBFI
    rest = ~flex

    print("=" * 104)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Qmax=%d=N^{%.4f}"
          % (N_, z, nC, len(Qs), Qs.max(), log(Qs.max()) / lN))
    print("  ΣA/|C| = %.6f   ΣE/|C| = %.6f   （门槛 0.30）"
          % (A_all.sum() / nC, E_all.sum() / nC))
    print("  ΣX/|C| = %.4f   （X_Q = c-区间长度，平凡上界，仅供参考）"
          % ((nC and sum((d['HI'] // int(Q)) - ((d['LO'] + int(Q) - 1) // int(Q)) + 1
                         for Q in Qs) / nC)))

    # ---- 主表：bound(alpha) = Σ_flex E + Σ_{m∈M(N^alpha)} d_{S∖flex}(m) ----
    drest = dcount(d, Qs[rest], LEN)
    Eflex = E_all[flex].sum()

    alphas = [0.18, 0.20, 0.22, 0.24, 0.26, 0.28, 0.30, 0.32, 0.36, 0.40, 0.45]
    print()
    print("  %-8s %-11s %-13s %-13s %-11s %-8s"
          % ("alpha", "y=N^a", "Σ_flex E/|C|", "尾项/|C|", "bound", "判定"))
    rows = []
    for al in alphas:
        y = max(int(round(N_ ** al)), z + 1)
        M = rough_M(d, y)
        tail = int(drest[M].sum()) / nC
        b = Eflex / nC + tail
        rows.append((al, y, b))
        print("  %-8.3f %-11d %-13.6f %-13.6f %-11.6f %-8s"
              % (al, y, Eflex / nC, tail, b, "PASS" if b <= 0.30 else "FAIL"))
    print()
    best = min(rows, key=lambda t: t[2])
    print("  ★ 最优 alpha = %.3f (y=%d)  bound = %.6f  %s"
          % (best[0], best[1], best[2], "PASS" if best[2] <= 0.30 else "FAIL"))
    print("    余量 = %.6f，即 %+.3f%%" % (0.30 - best[2], 100 * (best[2] / 0.30 - 1)))
    print()

    # ---- 对照：如果 flex 扩到 b <= N^mu ----
    print("  %-28s %-7s %-12s %-12s %-10s %-7s"
          % ("对照：flex 扩到 b≤N^mu", "#flex", "Σ_flex E/|C|", "尾/|C|", "bound", "判定"))
    yb = best[1]
    M = rough_M(d, yb)
    for mu in [2 / 7, 0.29, 0.30, 0.32, 0.34, 0.36, 0.40]:
        fl = fBV | (Bs <= N_ ** mu)
        dr = dcount(d, Qs[~fl], LEN)
        b = (E_all[fl].sum() + int(dr[M].sum())) / nC
        print("  %-28s %-7d %-12.6f %-12.6f %-10.6f %-7s"
              % ("mu = %.4f" % mu, int(fl.sum()), E_all[fl].sum() / nC,
                 int(dr[M].sum()) / nC, b, "PASS" if b <= 0.30 else "FAIL"))
    print()

    # ---- 参照：全用真值（上界变成恒等）与全用免费界 ----
    print("  参照 Σ_flex E/|C| = %.6f（flex=%d 个 Q）"
          % (Eflex / nC, int(flex.sum())))
    print("  参照 若剩余也全用真值：%.6f"
          % (A_all[flex].sum() / nC + A_all[rest].sum() / nC))
    print()


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    scan = "--scan" in sys.argv
    for a in args or ["8"]:
        run(10 ** int(a), scan)
