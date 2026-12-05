# l2var.py —— 把 a-层偏差 S_a 解释成「除子计数 n_a 的方差」
#
# 记号（N 为偶数，z = round(N^0.2)，C = {m in [N/3, 2N/3] : (m,P(z))=1, N-m 素数}）
#   对素数 a > z，令 C_a = {c : ac in C}
#   n_a(c) = #{b 素数 : b >= a, b | c, a*b^2 < 2N/3}     （即 m = a*c 里 b 的那一层）
#   则  sum_b A_ab = sum_{c in C_a} n_a(c)
#   而  sum_b E_ab = (nC/phi(a)) * sum_b 1/phi(b)
#   S_a = sum_b A_ab - sum_b E_ab
#
# 随机模型：若 c in C_a 上的 n_a 彼此独立、方差为 Var_a，
#   则 SD(S_a) ~= sqrt(|C_a| * Var_a)
# 本脚本比较实测 S_a 与这个预测，看 S_a/SD 是否 ~ N(0,1)。
#
# 若成立，则 (L^2-a) 条件「sum_a S_a^2 = O(sE)」退化为「n_a 在 C_a 上近似 Poisson」，
# 这是一个关于【除子函数】的命题，而不是关于 AP 素数分布的命题。
#
# 用法：python l2var.py 8

import numpy as np
import sys
from math import isqrt

I_CONST = 0.182383921175296
ALLOW = 0.30 - I_CONST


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
    return z, LO, LEN, Cm, int(Cm.sum())


def run(N):
    z, LO, LEN, C, nC = build_C(N)
    HI = 2 * N // 3
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(max(BMAX, N))  # 只用到 BMAX；这里保守不要
    pp = primes_upto(BMAX)

    # 每个 a 的 b 列表
    per_a = {}
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        bs = [int(b) for b in pp[(pp >= a) & (pp <= Bm)]]
        if bs:
            per_a[a] = bs

    print("  #a=%d" % len(per_a))

    rows = []
    for a, bs in sorted(per_a.items()):
        # C_a = {c : a*c in C}，c 取值 [ceil(LO/a), HI//a]
        clo = (LO + a - 1) // a
        chi = HI // a
        if chi < clo:
            continue
        cs = np.arange(clo, chi + 1)
        mval = a * cs
        ok = C[mval - LO]
        # n_a(c) = #{b | c, b in bs}，先在整个 [clo,chi] 上算，再取子集
        na = np.zeros(cs.size, dtype=np.int16)
        for b in bs:
            st = (-clo) % b
            na[st::b] += 1
        nab = na[ok]
        cs = cs[ok]
        if cs.size == 0:
            continue
        Aa = int(nab.sum())                       # = sum_b A_ab
        Ea = float(nC) * sum(1.0 / (a - 1) / (b - 1) for b in bs) * (a - 1) / (a - 1)
        # sum_b E_ab = sum_b nC / phi(ab)
        Ea = 0.0
        for b in bs:
            phi = a * (a - 1) if a == b else (a - 1) * (b - 1)
            Ea += nC / float(phi)
        Sa = Aa - Ea
        # 预测方差：用经验分布算 Var(n_a)
        mu = nab.mean()
        var = nab.var()
        pred = (cs.size * var) ** 0.5
        rows.append((a, cs.size, Aa, Ea, Sa, mu, var, pred, len(bs)))

    arr = np.array([[r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]] for r in rows], dtype=float)
    av, nca, Aa, Ea, Sa, mu, var, pred, nb = (arr[:, i] for i in range(9))

    sE = Ea.sum()
    sS2 = float((Sa * Sa).sum())
    sPred2 = float((pred * pred).sum())
    print("  sum|c_a|=%d  sum_b A_ab=%.0f  sum_b E_ab=%.1f  (|C|=%.0f)" %
          (int(nca.sum()), Aa.sum(), sE, nC))
    print("  Gamma_A = sum S_a^2 / sE = %.4f" % (sS2 / sE))
    print("  预测 sum SD_a^2 / sE   = %.4f     (实测/预测 = %.4f)" %
          (sPred2 / sE, sS2 / sPred2))
    zz = Sa / np.maximum(pred, 1e-12)
    print("  S_a/SD_a : mean %+.4f  std %.4f  min %+.2f  max %+.2f" %
          (zz.mean(), zz.std(), zz.min(), zz.max()))
    print("  mean n_a = %.4f   mean Var = %.4f   (Poisson 则两者相等)" %
          ((mu * nca).sum() / nca.sum(), (var * nca).sum() / nca.sum()))
    print()
    print("  --- 按 a 大小看 S_a/SD_a 是否随 a 漂移 ---")
    edges = [int(x) for x in np.quantile(av, [0, .2, .4, .6, .8, 1.0])]
    for k in range(5):
        lo, hi = edges[k], edges[k + 1] + 1
        msk = (av >= lo) & (av < hi)
        if msk.sum() == 0:
            continue
        print("    a in [%d,%d] : n=%d  mean %+.4f  std %.4f  Gamma_A档 %.3f  sumE档 %.4f" %
              (lo, hi - 1, int(msk.sum()), zz[msk].mean(), zz[msk].std(),
               (Sa[msk] ** 2).sum() / sE, Ea[msk].sum() / nC))
    print()
    print("  --- 预测最好的 5 个 a 与最差的 5 个 a ---")
    for i in np.argsort(zz)[:5]:
        print("    a=%-5d |c_a|=%-6d nb=%-4d mean_n=%.3f var=%.3f S=%+.2f pred=%.2f z=%+.2f"
              % (av[i], nca[i], nb[i], mu[i], var[i], Sa[i], pred[i], zz[i]))
    print()
    for i in np.argsort(zz)[-5:]:
        print("    a=%-5d |c_a|=%-6d nb=%-4d mean_n=%.3f var=%.3f S=%+.2f pred=%.2f z=%+.2f"
              % (av[i], nca[i], nb[i], mu[i], var[i], Sa[i], pred[i], zz[i]))


if __name__ == "__main__":
    args = sys.argv[1:]
    e = int(args[0]) if args else 8
    run(10 ** e)
