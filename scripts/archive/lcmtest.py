# lcmtest.py —— 检验 P-BR 分子能否塌缩成「一个纯算术量」
#
# 由 pbr_elem.py 的恒等式：
#     sum_Q A_Q^2 = sum_{Q,Q'} Aall(lcm(Q,Q'))
# 若模型  Aall(e) ~= |C| / phi(e)   在 e = lcm(Q,Q') 上成立，
# 则     sum_Q A_Q^2 ~= |C| * T ,   T := sum_{Q,Q' in QQ} 1 / phi(lcm(Q,Q'))
# 于是整个 P-BR 分子 = |C|*T - 2|C|*sum_m h(m) + |C|^2*sum_Q 1/phi(Q)^2
#
# T 是纯算术量：只涉及素数对集合 QQ = {ab : a,b 素, z<a<=b, ab^2<2N/3}，
# 与 N、与素数分布、与任何 AP 定理完全无关（它会随 QQ 变，但 QQ 是显式给定的）。
#
# 本脚本做三件事：
#   (1) 直接算 T，与 sumA^2/|C| 比较
#   (2) 抽查模型 Aall(e) vs |C|/phi(e) 在若干 lcm 上的精度
#   (3) 把 T 拆成对角/非对角，看谁主导
#
# 用法：python lcmtest.py 8

import numpy as np
import sys
from math import isqrt

I_CONST = 0.182383921175296


def sieve_bool(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    return np.nonzero(sieve_bool(n))[0].astype(np.int64)


def build_C(N):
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
    return z, LO, HI, Cm, int(Cm.sum())


def run(N):
    z, LO, HI, C, nC = build_C(N)
    LEN = HI - LO + 1
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    A_, B_, Q_ = [], [], []
    sumA = 0
    sumA2 = 0
    sphi = 0.0
    sphi2 = 0.0
    hm = np.zeros(LEN, dtype=np.float64)
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Q = a * b
            st = (-LO) % Q
            cnt = int(C[st::Q].sum()) if st < LEN else 0
            phi = a * (a - 1) if a == b else (a - 1) * (b - 1)
            A_.append(a)
            B_.append(b)
            Q_.append(Q)
            sumA += cnt
            sumA2 += cnt * cnt
            sphi += 1.0 / phi
            sphi2 += 1.0 / (float(phi) ** 2)
            if st < LEN:
                hm[st::Q] += 1.0 / phi

    A_ = np.array(A_, dtype=np.int64)
    B_ = np.array(B_, dtype=np.int64)
    Q_ = np.array(Q_, dtype=np.int64)
    nQ = Q_.size
    sh = float(hm[C].sum())
    print("  #Q=%d  sumA=%d  sumA2=%.6e  sum1/phi=%.6f  sum1/phi2=%.6e"
          % (nQ, sumA, sumA2, sphi, sphi2))
    print("  sumA2/|C| = %.6f   (这就是 T 应该等于的量)" % (sumA2 / float(nC)))

    # ---- 两两 lcm（分块，避免 22M 的 int64 数组堆爆内存）----
    def f(p):
        pf = p.astype(np.float64)
        return (pf - 1.0) / pf

    T = 0.0
    Td = 0.0
    CH = 300
    for s in range(0, nQ, CH):
        e0 = min(s + CH, nQ)
        ai = A_[s:e0, None]
        bi = B_[s:e0, None]
        Qi = Q_[s:e0, None]
        aj = A_[None, :]
        bj = B_[None, :]
        Qj = Q_[None, :]
        g = np.gcd(Qi, Qj)
        lcm = (Qi // g) * Qj
        # union 的 prod(1-1/p)：先并四个素数，去重
        pu = f(ai)
        pu = pu * np.where(bi != ai, f(bi), 1.0)
        pu = pu * np.where((aj != ai) & (aj != bi), f(aj), 1.0)
        pu = pu * np.where((bj != ai) & (bj != bi) & (bj != aj), f(bj), 1.0)
        philcm = lcm.astype(np.float64) * pu
        T += float((1.0 / philcm).sum())
        d = np.diagonal(philcm[s:e0, :]) if False else np.arange(e0 - s)
        Td += float((1.0 / philcm[d, s + d]).sum())

    print()
    print("  --- (1) T 与 sumA2/|C| 的比较 ---")
    print("    T                    = %.6f" % T)
    print("    sumA2/|C|            = %.6f" % (sumA2 / float(nC)))
    print("    |C|*T                = %.6e" % (nC * T))
    print("    sumA2                = %.6e" % sumA2)
    print("    |C|*T / sumA2        = %.6f   (模型精度)" % (nC * T / sumA2))

    print()
    print("  --- (3) T 的对角 / 非对角 ---")
    print("    对角  T_diag = %.6f   占 %.4f%%" % (Td, 100.0 * Td / T))
    print("    非对角        = %.6f   占 %.4f%%" % (T - Td, 100.0 * (T - Td) / T))
    print("    T_diag 与 sum1/phi = %.6f 的比 = %.6f" % (sphi, Td / sphi))

    # ---- (2) 抽查模型 ----
    print()
    print("  --- (2) 抽查 Aall(e) vs |C|/phi(e)，取贡献最大的若干 (i,j) ---")
    contrib = 1.0 / philcm
    idx = np.dstack(np.unravel_index(np.argsort(contrib, axis=None)[-8:], contrib.shape))[0]
    for (i, j) in idx[::-1]:
        e = int(lcm[i, j])
        st = (-LO) % e
        aa = int(C[st::e].sum()) if st < LEN else 0
        model = nC / philcm[i, j]
        print("    i=%-4d j=%-4d Q=%d*%d / %d*%d  lcm=%-12d Aall=%-6d model=%-9.1f ratio=%.3f  contrib=%.3e"
              % (i, j, A_[i], B_[i], A_[j], B_[j], e, aa, model,
                 (aa / model if model > 0 else 0), contrib[i, j]))

    print()
    print("  --- 用模型重算 sumD^2 ---")
    d_model = nC * T - 2.0 * nC * sh + nC * nC * sphi2
    d_true = sumA2 - 2.0 * nC * sh + nC * nC * sphi2
    print("    sumD2(模型) = %.6e" % d_model)
    print("    sumD2(真值) = %.6e" % d_true)
    print("    比          = %.6f" % (d_model / d_true))
    print("    gamma(模型) = %.6f   gamma(真值) = %.6f"
          % (d_model / (nC * sphi), d_true / (nC * sphi)))


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args:
        args = ["8"]
    for e in args:
        run(10 ** int(e))
