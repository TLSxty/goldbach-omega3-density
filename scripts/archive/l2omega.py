# l2omega.py —— 验证一个结构性事实：Q|m 且 Q=ab (ab^2<2N/3) 强迫 m 至少含 3 个 >z 的素因子
#
# 推导（纯逻辑，无数论输入）：
#   m ∈ C  =>  m 是 z-粗糙
#   Q = ab | m, a,b 都是 >z 的素数, 且 ab^2 < 2N/3
#   写 m = Q*n，则 n = m/Q 也是 z-粗糙（Q 的素因子都 >z）
#   若 n = 1：m = ab，而 ab^2 = m*b > (N/3)*z >> 2N/3，与 ab^2<2N/3 矛盾
#   故 n > 1，且 n 是 z-粗糙 => n >= z+1
#   于是 m = a*b*n 至少有 3 个 >z 的素因子
#
# 推论：d_S(m) := #{Q∈S : Q|m} = 0 除非 Ω_z(m) >= 3。
# 这也是 Σ_Q A_Q = Σ_{m∈C} d_S(m) 只有 0.158|C| 的根本原因（绝大多数 m 只有 1~2 个素因子）。
#
# 本脚本：
#   1. 用 SPF 剥离法算 [LO,HI] 上每个整数的 Ω（因为 m ∈ C 是 z-粗糙，Ω_z(m)=Ω(m)）
#   2. 统计 m ∈ C 上 Ω 的分布、每档的平均 d_S
#   3. 验证 d_S(m)=0 for Ω<3
#   4. 给出「纯组合上界」6*N4+3*N3 与真值 Σd_S 的比值，判断初等路线够不够
#
# 用法: python l2omega.py 7 8

import numpy as np
import sys
from math import isqrt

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
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Cm=Cm, As=As, Bs=Bs, Qs=As * Bs)

def omega_all(LO, HI):
    """返回 [LO,HI] 上每个整数的 Ω（素因子个数，带重数）"""
    LEN = HI - LO + 1
    arr = np.arange(LO, HI + 1, dtype=np.int64)
    cnt = np.zeros(LEN, dtype=np.int8)
    for p in primes_upto(isqrt(HI)):
        p = int(p)
        st = ((LO + p - 1) // p) * p
        if st > HI: continue
        idx = np.arange(st - LO, LEN, p)
        v = arr[idx]
        while True:
            m = (v % p == 0)
            if not m.any(): break
            sub = idx[m]
            cnt[sub] += 1
            arr[sub] //= p
            v = arr[idx]
    cnt += (arr > 1)
    return cnt

def run(N):
    d = setup(N)
    N_, z, nC, LO, HI = d['N'], d['z'], d['nC'], d['LO'], d['HI']
    Qs, As, Bs = d['Qs'], d['As'], d['Bs']
    nQ = len(Qs)
    print("=" * 100)
    print("N=%.0e z=%d |C|=%d #Q=%d" % (N_, z, nC, nQ))

    # d_S(m)
    dS = np.zeros(HI - LO + 1, dtype=np.int8)
    for Q in Qs:
        Q = int(Q)
        st = ((LO + Q - 1) // Q) * Q
        if st <= HI: dS[st - LO::Q] += 1
    omega = omega_all(LO, HI)

    maskC = d['Cm']
    oc = omega[maskC]
    dc = dS[maskC]
    print("  Σ_{m∈C} d_S(m) = %d = %.6f|C|   （应与 ΣA 一致）"
          % (int(dc.sum()), dc.sum() / nC))
    print()
    print("  %-8s %-12s %-12s %-14s %-14s" % ("Ω", "#m∈C", "占比", "Σd_S", "平均 d_S"))
    for k in range(1, 9):
        sel = (oc == k)
        nk = int(sel.sum())
        if nk == 0: continue
        sk = int(dc[sel].sum())
        print("  %-8d %-12d %-12.6f %-14d %-14.4f"
              % (k, nk, nk / nC, sk, sk / nk))
    print()
    # 验证：Ω<3 时 d_S 必须全为 0
    low = (oc < 3)
    viol = int((dc[low] > 0).sum())
    print("  ★ 验证 d_S(m)=0 for Ω<3 ：违反 %d 个 （必须为 0）" % viol)
    print("  ★ Ω=3 的 m 平均 d_S = %.4f，Ω=4 的 m 平均 d_S = %.4f"
          % (dc[oc == 3].sum() / max(1, (oc == 3).sum()),
             dc[oc == 4].sum() / max(1, (oc == 4).sum()) if (oc == 4).any() else 0.0))
    print()
    # 纯组合上界 vs 真值
    N3 = int((oc == 3).sum()); N4 = int((oc == 4).sum())
    print("  【初等组合上界的空间有多大】")
    print("    Σd_S 真值            = %.6f|C|" % (dc.sum() / nC))
    print("    3·N3/|C|             = %.6f|C|" % (3 * N3 / nC))
    print("    (3N3+6N4)/|C|        = %.6f|C|" % ((3 * N3 + 6 * N4) / nC))
    print("    门槛 0.30|C|")
    print()
    print("    比值 (3N3+6N4)/真值  = %.2f 倍" % (((3 * N3 + 6 * N4)) / max(1, dc.sum())))
    print()

if __name__ == "__main__":
    for a in sys.argv[1:] or ["7"]:
        run(10 ** int(a))
