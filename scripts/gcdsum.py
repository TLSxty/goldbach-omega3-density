# gcdsum.py —— 把 sum_Q A_Q^2 换成「gcd 分解」，看它是否退回纯乘性对象
#
# 恒等式（初等）：
#   sum_Q A_Q^2 = sum_Q (sum_{m in C} [Q|m])^2
#               = sum_{m,m' in C} N(gcd(m,m')),      N(g) := #{Q in QQ : Q | g}
# 再用 Mobius 反演：
#   N(gcd) = sum_{e | gcd} M(e),   M(e) := sum_{g|e} N(g) mu(e/g)
# 于是
#   sum_Q A_Q^2 = sum_e M(e) * Aall(e)^2,    Aall(e) := #{m in C : e | m}
#
# 关键：Aall(e) 是「C 中能被 e 整除的个数」——纯可除性计数，不是 AP 素数计数。
# 若这个分解收敛得快（少数 e 主导），那么 P-BR 就可能完全不需要 AP 定理，
# 只需对 Aall(e) 用 Selberg 上界筛（其期望值是 nC * rho(e)/e）。
#
# 本脚本：(1) 直接算 sum_Q A_Q^2；(2) 用分解算；(3) 对照「乘性模型」
#   model = sum_e M(e) * (nC*rho(e)/e)^2
# 三者对得上就说明分解正确，且误差结构清楚。

import numpy as np
import sys
from math import isqrt


def sieve(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= n:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return s


def primes_upto(n):
    return np.nonzero(sieve(n))[0]


def spf_table(n):
    """最小素因子表，0 表示素数本身"""
    spf = np.zeros(n + 1, dtype=np.int32)
    for p in range(2, isqrt(n) + 1):
        if spf[p] == 0:
            sl = spf[p * p::p]
            sl[sl == 0] = p
    return spf


def build(N):
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)

    base = N - HI
    pv = np.ones(LEN, dtype=bool)
    for p in sp:
        p = int(p)
        st = (-base) % p
        if base + st == p:
            st += p
        if st < LEN:
            pv[st::p] = False
    pv = pv[::-1]

    rough = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            rough[st::p] = False

    return z, LO, HI, LEN, sp, (pv & rough)


def run(N, EMAXF):
    z, LO, HI, LEN, sp, C = build(N)
    nC = int(C.sum())
    EMAX = int(N * EMAXF)
    print("N=%d z=%d |C|=%d EMAX=%.2e" % (N, z, nC, EMAX))

    Y = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)

    Qs = []
    for a in pp[(pp > z) & (pp <= Y)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            if a * b <= EMAX:
                Qs.append((a, b, a * b))

    # ---- (1) 直接算 ----
    sA = 0.0
    sA2 = 0.0
    for (a, b, Q) in Qs:
        st = (-LO) % Q
        A = int(C[st::Q].sum()) if st < LEN else 0
        sA += A
        sA2 += A * A
    print("  [直接] #Q=%d  sumA=%.0f  sumA^2=%.6e" % (len(Qs), sA, sA2))

    # ---- (2) gcd 分解 ----
    Nq = np.zeros(EMAX + 1, dtype=np.int32)
    for (a, b, Q) in Qs:
        Nq[Q::Q] += 1                       # Nq[e] = #{Q : Q | e}
    print("  Nq 非零个数 = %d" % int((Nq > 0).sum()))

    spf = spf_table(EMAX)

    def factors(e):
        f = []
        while e > 1:
            p = int(spf[e])
            if p == 0:
                p = e
            f.append(p)
            e //= p
        return f

    # 只对 Nq(e)>0 的 e 需要 M(e)；M(e)=0 若 e 无 Q 因子
    idx = np.nonzero(Nq)[0]
    sDec = 0.0
    sModel = 0.0
    terms = []
    for e in idx:
        e = int(e)
        if e < 1681:
            continue
        # 枚举 e 的因子 g，算 M(e) = sum_{g|e} Nq[g] * mu(e/g)
        f = factors(e)
        # 生成因子列表
        divs = [1]
        for p in f:
            divs = divs + [d * p for d in divs]
        # e 是平方自由的概率不高；用去重后的因子集
        divs = sorted(set(divs))
        M = 0
        for g in divs:
            ng = int(Nq[g])
            if ng == 0:
                continue
            q = e // g
            # mu(q)
            if q == 1:
                mu = 1
            else:
                qq = q
                mu = 1
                ok = True
                while qq > 1:
                    p = int(spf[qq])
                    if p == 0:
                        p = qq
                    qq //= p
                    if qq % p == 0:
                        ok = False
                        break
                    mu = -mu
                if not ok:
                    mu = 0
            if mu:
                M += ng * mu
        if M == 0:
            continue
        st = (-LO) % e
        Ae = int(C[st::e].sum()) if st < LEN else 0
        # 乘性模型 rho(e)/e
        rho = 1.0
        for p in set(f):
            pt = int(p)
            rho *= (1.0 if (N % pt == 0) else 2.0)
        model = nC * rho / e
        sDec += M * Ae * Ae
        sModel += M * model * model
        terms.append((abs(M) * Ae * Ae, e, M, Ae, model))

    print("  [分解] sum_e M(e)Aall(e)^2 = %.6e" % sDec)
    print("  [模型] sum_e M(e)(nC*rho/e)^2 = %.6e" % sModel)
    print("  分解/直接 = %.6f" % (sDec / sA2 if sA2 else float('nan')))
    print()
    terms.sort(reverse=True)
    tot = sum(t[0] for t in terms)
    print("  --- 贡献最大的 15 个 e ---")
    cum = 0.0
    for (w, e, M, Ae, model) in terms[:15]:
        cum += w
        print("    e=%-8d M=%-6d Aall=%-6d model=%8.1f  Aall/model=%6.3f  占%.1f%% 累计%.1f%%"
              % (e, M, Ae, model, Ae / model if model else 0, 100 * w / tot, 100 * cum / tot))
    print()
    # 收敛性：按 e 的规模看累计
    print("  --- 按 e 的规模累计 ---")
    for E in [10 ** 4, 10 ** 5, 10 ** 6, 10 ** 7, EMAX]:
        part = sum(t[0] for t in terms if t[1] <= E)
        print("    e <= %.0e : %.4e  (%.1f%%)" % (E, part, 100 * part / tot if tot else 0))
    print()


if __name__ == "__main__":
    args = sys.argv[1:]
    e = int(args[0]) if args else 7
    f = float(args[1]) if len(args) > 1 else 0.05
    run(10 ** e, f)
