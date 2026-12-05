# l2free3.py —— 决定性检验：完全不用分布信息（θ = 0）时，纯免费界够不够？
#
# 观察：Σ_Q F_Q(y) 可以换成对 m 的计数。因为 m = Qc 且 m 是 z-粗糙的，
#   则 c = m/Q 自动也是 z-粗糙的（Q 的素因子都 > z）。所以
#       Σ_Q F_Q(y) = Σ_{m ∈ [N/3,2N/3], m z-粗糙} 1{N-m y-粗糙} · d_S(m)
#   其中 d_S(m) = #{Q ∈ S : Q | m},  S = {ab : z < a <= b 素, ab^2 < 2N/3}
# 这是一个纯乘性对象：没有等差数列、没有 AP 分布输入。
#
# 于是问题变成：
#   T(y) := Σ_Q F_Q(y) / |C|
#   T(y) 关于 y 单调下降，T(sqrt) = ΣA（真值）, T(z) 是"什么都不筛"。
#   若存在 y 使 T(y) <= 0.30，则 P3 <= 3/10 只需二维筛，不需要任何分布定理。
#
# 本脚本做三件事：
#   (1) 两条独立代码路径互相验证（按 Q 求和 vs 按 m 加权求和）
#   (2) 扫 y，给出 T(y) 曲线与最小值
#   (3) 扫 (θ, y) 平面，给出 θ_min(y) 与可行域
#
# 用法：python l2free3.py 8      （参数是指数）

import numpy as np
import sys
from math import isqrt

TARGET = 0.30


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
    return np.nonzero(sieve_bool(int(n)))[0].astype(np.int64)


def bigfac(N, z):
    t = N
    out = set()
    for p in primes_upto(isqrt(N) + 1):
        p = int(p)
        while t % p == 0:
            t //= p
            if p > z:
                out.add(p)
    if t > 1:
        out.add(t)
    return out


def setup(N):
    N = int(N)
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1
    sp = primes_upto(isqrt(HI) + 1)
    Nf = bigfac(N, z)

    C = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            C[st::p] = False
    base = N - LO
    for p in sp:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            C[st::p] = False
    nC = int(C.sum())

    Yc = int((2.0 * N / 3.0) ** (1.0 / 3.0)) + 1
    BMAX = int((2.0 * N / (3.0 * (z + 1))) ** 0.5) + 2
    pp = primes_upto(BMAX)
    Qs, Qa, Qb = [], [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a:
            continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b)
            Qs.append(a * b)
            Qa.append(a)
            Qb.append(b)
    return dict(N=N, z=z, LO=LO, HI=HI, LEN=LEN, sp=sp, Nf=Nf, C=C, nC=nC,
                Q=np.array(Qs, dtype=np.int64),
                Qa=np.array(Qa, dtype=np.int64),
                Qb=np.array(Qb, dtype=np.int64))


def rough_ind(d, y):
    """m z-粗糙 且 N-m y-粗糙 的指示数组。y=None 表示 N-m 素数。"""
    N, z, LO, HI, LEN, sp = d['N'], d['z'], d['LO'], d['HI'], d['LEN'], d['sp']
    s = np.ones(LEN, dtype=bool)
    for p in sp[sp <= z]:
        p = int(p)
        st = (-LO) % p
        if st < LEN:
            s[st::p] = False
    base = N - LO
    plist = sp if y is None else sp[sp <= y]
    for p in plist:
        p = int(p)
        st = base % p
        if base - st == p:
            st += p
        if st < LEN:
            s[st::p] = False
    return s


def F_by_Q(d, s):
    """按 Q 求和：F[i] = #(s 在窗口内的第 Q 倍数)"""
    LO, LEN, Q = d['LO'], d['LEN'], d['Q']
    Nf = d['Nf']
    F = np.zeros(len(Q), dtype=np.int32)
    for i in range(len(Q)):
        Qq = int(Q[i])
        st = (-LO) % Qq
        if st < LEN:
            F[i] = s[st::Qq].sum()
    zr = np.array([(int(d['Qa'][i]) in Nf) or (int(d['Qb'][i]) in Nf)
                   for i in range(len(Q))])
    F[zr] = 0
    return F


def F_by_m(d, s):
    """按 m 加权求和：用 d_S(m) 计数器。返回标量。"""
    LO, LEN, Q = d['LO'], d['LEN'], d['Q']
    dm = np.zeros(LEN, dtype=np.int8)
    for i in range(len(Q)):
        Qq = int(Q[i])
        st = (-LO) % Qq
        if st < LEN:
            dm[st::Qq] += 1
    return int((dm[s].astype(np.int64)).sum())


def run(N, ys=None):
    d = setup(N)
    N, z, nC = d['N'], d['z'], d['nC']
    nQ = len(d['Q'])
    Qmax = int(d['Q'].max())
    Q0 = np.zeros(nQ, dtype=bool)
    Nf = d['Nf']
    for i in range(nQ):
        if (int(d['Qa'][i]) in Nf) or (int(d['Qb'][i]) in Nf):
            Q0[i] = True

    print("=" * 108)
    print("N=%.0e  z=%d  |C|=%d  #Q=%d  Qmax=%d" % (N, z, nC, nQ, Qmax))
    print("零行(主项≡0)的 Q 数 = %d" % int(Q0.sum()))

    if ys is None:
        ys = [(50, 50), (100, 100), (150, 150), (200, 200), (300, 300),
              (500, 500), (1000, 1000), (3000, 3000), (10000, 10000),
              (30000, 30000), (10 ** 9, None)]
    else:
        ys = [(y, (None if y is None else y)) for y in ys]

    # ---- (1) 双路径校验（只在第一个 y 上做，节省时间）
    first = ys[0]
    s1 = rough_ind(d, first[1])
    F1 = F_by_Q(d, s1)
    tot1 = int(F1.sum())
    tot2 = F_by_m(d, s1)
    print("  校验(y=%s)：按Q求和=%d  按m加权=%d  差=%d"
          % (first[0], tot1, tot2, tot1 - tot2))
    del s1

    # ---- (2) 扫 y
    print()
    print("  (2) T(y) = Σ_Q F_Q(y)/|C|   —— y=None 是素数（真值 ΣA/|C|）")
    tab = {}
    for lab, y in ys:
        s = rough_ind(d, y)
        F = F_by_Q(d, s)
        del s
        T = int(F.sum()) / nC
        tab[lab] = (T, F.copy())
        mark = "  <== 0.30 以下" if T <= TARGET else ""
        print("    y = %-10s  T = %.6f   (余量 %.4f)%s"
              % (str(lab), T, TARGET - T, mark))
    # 最小值
    bestlab = min(tab, key=lambda k: tab[k][0])
    print("    → 最小 T = %.6f at y = %s" % (tab[bestlab][0], bestlab))
    del tab, F

    # ---- (3) 扫 (θ, y)
    print()
    print("  (3) 可行矩阵：ΣE(头) + ΣF(尾)，行=θ")
    thetas = [0.20, 0.30, 0.40, 0.45, 0.475, 0.50, 0.525, 0.55, 0.575, 0.60, 0.625]
    head = {}
    for th in thetas:
        X = N ** th
        h = d['Q'] <= X
        nz = ~Q0
        E = np.where(h & nz, nC / d['Q'].astype(np.float64), 0.0)
        head[th] = (h, E.sum() / nC)
    # 每 y 的尾和（尾 = 全部 - 头）
    tail = {}
    for lab, y in ys:
        s = rough_ind(d, y)
        F = F_by_Q(d, s)
        del s
        arr = {}
        for th in thetas:
            h = head[th][0]
            arr[th] = float(F[~h].sum()) / nC
        tail[lab] = arr
        del F

    labs = [l for l, _ in ys]
    hdr = "  %-7s %-8s" % ("theta", "ΣE头")
    for l in labs:
        hdr += " %-7s" % str(l)
    print(hdr)
    feas = {}
    for th in thetas:
        h, se = head[th]
        line = "  %-7.3f %-8.4f" % (th, se)
        for l in labs:
            tot = se + tail[l][th]
            m = "*" if tot <= TARGET else " "
            line += " %-6.4f%s" % (tot, m)
            if tot <= TARGET:
                feas.setdefault(l, []).append(th)
        print(line)
    print()
    print("  每个 y 下可行的最小 θ：")
    for l in labs:
        if l in feas:
            print("    y = %-10s ⟹ θ_min = %.3f" % (str(l), min(feas[l])))
        else:
            print("    y = %-10s ⟹ 全部不可行" % str(l))
    print()


if __name__ == "__main__":
    for e in [int(x) for x in (sys.argv[1:] or ["8"])]:
        run(10 ** e)
