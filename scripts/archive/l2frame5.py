# l2frame5.py —— 把 a-层第二矩 sum_a A_a^2 拆成「对角线 + 非对角」
#
# 关键：归一化后 sum_a S_a^2 里唯一没算过的是 sum_a A_a^2。
#      而 sum_a A_a^2 = sum_m sum_{a|m} n_a(m)^2              <-- 对角 (m1=m2)
#                     + sum_{m1!=m2, 共享 a} n_a(m1) n_a(m2)   <-- 非对角
# 若对角线占压倒性多数，则 a-层 L^2 条件可由「m 的因数结构」单独控制，
# 不需要任何模数分布定理 —— 这正是它比全 Q 层 L^2 更容易的地方。
#
# 记号：n_a(m) = #{b : ab | m, a<=b, ab^2 < 2N/3, b 素, b>z}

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
    return Cm, LO, HI, z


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


def run(N):
    Cm, LO, HI, z = build(N)
    nC = int(Cm.sum())
    LEN = HI - LO + 1
    qs = qlist(N, z)

    # per-Q: A_Q 与 它在 C 中的位置
    A = {}
    pos = {}
    for (a, b, Q) in qs:
        st = (-LO) % Q
        if st >= LEN:
            A[Q] = 0
            pos[Q] = np.zeros(0, dtype=np.int64)
            continue
        sel = np.nonzero(Cm[st::Q])[0]
        A[Q] = int(sel.shape[0])
        pos[Q] = st + sel * Q

    sA = sum(A.values())
    sA2 = sum(v * v for v in A.values())

    # m -> 它的 Q 列表（只对出现在 C 中的 m）
    per_m = {}
    for (a, b, Q) in qs:
        for p in pos[Q]:
            per_m.setdefault(int(p), []).append((a, b, Q))

    # 对角线: sum_m sum_{a|m} n_a(m)^2
    diag = 0
    multi_a = 0          # 有多少 (m,a) 对出现在不止一个 b 上
    depth = {}
    for p, lst in per_m.items():
        cnt = {}
        for (a, b, Q) in lst:
            cnt[a] = cnt.get(a, 0) + 1
        s = 0
        for a, c in cnt.items():
            s += c * c
            if c > 1:
                multi_a += 1
        diag += s
        d = len(lst)
        depth[d] = depth.get(d, 0) + 1

    print("N=%d  z=%d  |C_N|=%d  #Q=%d  #a=%d"
          % (N, z, nC, len(qs), len(set(a for a, b, Q in qs))))
    print("  sum_Q A_Q = %d  (%.6f |C|)" % (sA, sA / nC))
    print("  sum_Q A_Q^2 = %d" % sA2)
    print("  sum_a A_a^2  = %d" % sA2)   # 同值：A_a 是 a 层和，sum_a A_a = sum_Q A_Q 但平方不同
    # 注意：上面的 sA2 是 sum_Q A_Q^2，不是 sum_a A_a^2。重算：
    Aa = {}
    for (a, b, Q) in qs:
        Aa[a] = Aa.get(a, 0) + A[Q]
    sAa2 = sum(v * v for v in Aa.values())
    print("  sum_a A_a^2  = %d" % sAa2)
    print()
    print("  ---- 对角 / 非对角拆分 ----")
    print("    对角线 (m1=m2)   = %d   (%.2f%% of sum_a A_a^2)"
          % (diag, 100.0 * diag / sAa2))
    print("    非对角 (m1!=m2) = %d   (%.2f%%)"
          % (sAa2 - diag, 100.0 * (sAa2 - diag) / sAa2))
    print("    对角线 / sum_a A_a = %.4f" % (diag / float(sAa2 and sum(Aa.values()))))
    print()
    print("  ---- 每个 m 被多少个 Q 整除 ----")
    tot = sum(depth.values())
    for d in sorted(depth):
        print("    %d 个 Q : %8d 个 m  (%.2f%%)"
              % (d, depth[d], 100.0 * depth[d] / tot))
    print("    被计入 (m,Q) 对总数 = %d = sum_Q A_Q = %d"
          % (tot, sA))
    print("    其中同一 a 下有多个 b 的 (m,a) 对 = %d" % multi_a)
    print()
    print("  ---- 与主项比较（plain 口径 E=|C|/Q）----")
    sEplain = sum(nC / float(Q) for (a, b, Q) in qs)
    EAa = {}
    for (a, b, Q) in qs:
        EAa[a] = EAa.get(a, 0.0) + nC / float(Q)
    sEAa2 = sum(v * v for v in EAa.values())
    print("    sum_a E_a      = %.2f" % sum(EAa.values()))
    print("    sum_a E_a^2    = %.2f" % sEAa2)
    print("    sum_a A_a^2    = %d" % sAa2)
    print("    比值 sum A_a^2 / sum E_a^2 = %.3f  (iid 期望 1)" % (sAa2 / sEAa2))
    print()
    return dict(N=N, nC=nC, sAa2=sAa2, diag=diag, sEAa2=sEAa2,
                sEplain=sEplain, sAa=sum(Aa.values()))


if __name__ == "__main__":
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))
        print("-" * 78)
