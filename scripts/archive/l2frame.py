# l2frame.py —— 「L² Selberg–Bombieri（双素数模数版）」的结构实测
#
# 目标：把 P-BR 的第二矩要求变成一个可以逐项核对的结构分解，并用对照实验
#       判定 C_N 的「亚 Poisson 性」是真实结构还是抽样假象。
#
# 记号：
#   m = N - p，m ∈ [LO, HI] = [N/3+1, 2N/3]
#   Cm[m-LO] = 1  <=>  m 是 z-粗糙(z=N^{1/5}) 且 N-m 是素数
#   Q = a*b，a <= b 素数，a,b > z，a*b^2 < 2N/3
#   A_Q = #{m ∈ C_N : Q | m}，E_Q = |C_N|/phi(Q)，D_Q = A_Q - E_Q
#   gamma = sum D_Q^2 / sum E_Q        （Poisson 随机集的基准值是 1）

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


def build_masks(N):
    """返回 (pv, rough, LO, HI, z, sp)
       pv[i]=1 <=> N-(LO+i) 是素数
       rough[i]=1 <=> LO+i 是 z-粗糙
    """
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)

    pv = np.ones(LEN, dtype=bool)
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            pv[st::p] = False

    rough = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            rough[st::p] = False

    return pv, rough, LO, HI, z, sp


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
            b = int(b)
            out.append((a, b, a * b))
    return out


def phiQ(a, b):
    return float(a * (a - 1)) if a == b else float((a - 1) * (b - 1))


def stats(M, LO, qs):
    nC = int(M.sum())
    if nC == 0:
        return None
    sE = sD = sD2 = sDab = 0.0
    zq = []
    per_a = {}
    for (a, b, Q) in qs:
        st = (-LO) % Q
        if st >= M.shape[0]:
            continue
        A = int(M[st::Q].sum())
        E = nC / phiQ(a, b)
        D = A - E
        sE += E
        sD += D
        sD2 += D * D
        sDab += abs(D)
        if E > 0:
            zq.append(D / (E ** 0.5))
        if a not in per_a:
            per_a[a] = [0, 0.0, 0.0]      # n_b, sum D, sum D^2
        per_a[a][0] += 1
        per_a[a][1] += D
        per_a[a][2] += D * D
    return dict(nC=nC, sE=sE, sD=sD, sD2=sD2, sDab=sDab,
                zq=np.array(zq), per_a=per_a)


def main():
    N = 10 ** int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 8
    pv, rough, LO, HI, z, sp = build_masks(N)
    Cm = pv & rough
    nC = int(Cm.sum())
    qs = qlist(N, z)
    print("N=%d  z=%d  |C_N|=%d  #Q=%d  (|pv|=%d, |rough|=%d)"
          % (N, z, nC, len(qs), int(pv.sum()), int(rough.sum())))
    print()

    # ---------- A. 「单变量重写」恒等式核对 ----------
    print("=== A. A_Q = #{c : c 粗糙, N-Qc 素数} 的恒等式核对 ===")
    rng = np.random.default_rng(20261203)
    for idx in rng.choice(len(qs), 4, replace=False):
        a, b, Q = qs[idx]
        st = (-LO) % Q
        A1 = int(Cm[st::Q].sum())
        # 直接按 c 求和
        c_lo = (LO + Q - 1) // Q
        c_hi = HI // Q
        cc = np.arange(c_lo, c_hi + 1, dtype=np.int64)
        if len(cc) > 0:
            mval = Q * cc
            ok_r = rough[mval - LO]
            ok_p = pv[mval - LO]
            A2 = int((ok_r & ok_p).sum())
        else:
            A2 = 0
        print("  a=%-5d b=%-6d Q=%-9d  A_Q=%-6d  c-求和=%-6d  c 范围=[%d,%d]  %s"
              % (a, b, Q, A1, A2, c_lo, c_hi, "OK" if A1 == A2 else "MISMATCH"))
    print()

    # ---------- B. 真实集的第二矩与单边余量 ----------
    st_true = stats(Cm, LO, qs)
    gam = st_true['sD2'] / st_true['sE']
    print("=== B. 真实 C_N ===")
    print("  sumA/|C| = %.6f     (门槛 0.30，余量 %.2f x)"
          % ((st_true['sE'] + st_true['sD']) / nC,
             0.30 / ((st_true['sE'] + st_true['sD']) / nC)))
    print("  sumE/|C| = %.6f   sumD/|C| = %.6f   sum|D|/|C| = %.6f"
          % (st_true['sE'] / nC, st_true['sD'] / nC, st_true['sDab'] / nC))
    print("  sumD^2 = %.2f    gamma = sumD2/sumE = %.4f   (Poisson 基准 1)"
          % (st_true['sD2'], gam))
    print("  z_Q = D_Q/sqrt(E_Q):  mean %+.4f  std %.4f  min %+.2f  max %+.2f"
          % (st_true['zq'].mean(), st_true['zq'].std(),
             st_true['zq'].min(), st_true['zq'].max()))
    print()

    # ---------- C. 对照实验：亚 Poisson 性是结构还是抽样 ----------
    print("=== C. 对照实验（同一 Q 集、同一规模，只换集合）===")
    dens = nC / float(Cm.shape[0])
    print("  %-28s %10s %10s" % ("集合", "gamma", "std(z_Q)"))
    print("  %-28s %10.4f %10.4f" % ("真实 C_N", gam, st_true['zq'].std()))

    # C1: 均匀随机同规模
    for trial in range(2):
        m1 = rng.random(Cm.shape[0], dtype=np.float32) < dens
        extra = int(m1.sum()) - nC
        if extra > 0:
            m1[np.nonzero(m1)[0][:extra]] = False
        elif extra < 0:
            m1[np.nonzero(~m1)[0][:-extra]] = True
        s1 = stats(m1, LO, qs)
        print("  %-28s %10.4f %10.4f"
              % ("均匀随机 #%d" % (trial + 1), s1['sD2'] / s1['sE'], s1['zq'].std()))
        del m1, s1

    # C2: 只保留「N-m 素数」，随机抽 nC 个（去掉粗糙性相关性）
    pos_pv = np.nonzero(pv)[0]
    if len(pos_pv) > nC:
        sel = rng.choice(len(pos_pv), nC, replace=False)
        m2 = np.zeros(Cm.shape[0], dtype=bool)
        m2[pos_pv[sel]] = True
        s2 = stats(m2, LO, qs)
        print("  %-28s %10.4f %10.4f"
              % ("仅 'N-m 素数' 随机子集", s2['sD2'] / s2['sE'], s2['zq'].std()))
        del m2, s2

    # C3: 只保留「m z-粗糙」，随机抽 nC 个
    pos_r = np.nonzero(rough)[0]
    if len(pos_r) > nC:
        sel = rng.choice(len(pos_r), nC, replace=False)
        m3 = np.zeros(Cm.shape[0], dtype=bool)
        m3[pos_r[sel]] = True
        s3 = stats(m3, LO, qs)
        print("  %-28s %10.4f %10.4f"
              % ("仅 'm z-粗糙' 随机子集", s3['sD2'] / s3['sE'], s3['zq'].std()))
        del m3, s3
    print()

    # ---------- D. a-层色散：固定 a，看 b 方向是否有抵消 ----------
    print("=== D. a-层色散（固定 a，b 方向求和）===")
    per_a = st_true['per_a']
    V = st_true['sD2']
    disp = sum(v[1] * v[1] for v in per_a.values())
    nb_bar = sum(v[0] for v in per_a.values()) ** 2 / float(len(per_a))
    print("  sum_{a,b} D^2 = V = %.2f" % V)
    print("  sum_a (sum_b D)^2 = Disp = %.2f" % disp)
    print("  Disp/V = %.4f    （iid: 1；完全同号: ~n_b；负相关: <1）" % (disp / V))
    print("  平均每 a 的 b 个数 = %.2f"
          % (sum(v[0] for v in per_a.values()) / float(len(per_a))))
    rows = sorted(per_a.items(), key=lambda kv: -kv[1][2])[:8]
    print("  %-6s %6s %12s %14s %8s" % ("a", "n_b", "sum_b D", "sum_b D^2", "比值"))
    for a, v in rows:
        print("  %-6d %6d %12.2f %14.2f %8.3f"
              % (a, v[0], v[1], v[2], (v[1] * v[1]) / v[2] if v[2] > 0 else 0.0))
    print()

    # ---------- E. 若只按 a 层（把 b 的偏差全部抹平）能到多少 ----------
    print("=== E. 假设「对每个 a，sum_b D_ab = 0」时的上界 ===")
    # 此时 sum_Q D_Q 只剩高阶，但 sum|D| 仍需要；这里只报一个诊断尺度
    print("  实际 sum_Q D_Q / |C| = %.6f   （允许 0.117616）"
          % (st_true['sD'] / nC))
    print("  实际 sum_Q |D_Q| / |C| = %.6f" % (st_true['sDab'] / nC))
    print()


if __name__ == "__main__":
    main()
