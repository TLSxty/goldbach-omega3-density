# l2prov2.py —— 修正版：可证上界 = X_Q · Π_{p<=z}(1-ρ_p/p) · Π_{z<p<=u_Q}(1-1/p)
#                              u_Q = min(y0, sqrt(X_Q))   （区间型序列的可证筛深）
#
# 相对 l2prov.py 的修正：前缀乘积必须从 z 之后起算。
# 原先 lpref 含了 p<=z 的因子，而这些已在 Π_{p<=z}(1-ρ_p/p) 里乘过，
# 重复计入使上界被压小约 6.8 倍（0.0614 而非 0.414）。这是错误方向（真值必须 <= 上界）。
#
# 局部密度 ρ_p（对 c-区间 I_Q 而言，两个条件的剩余类数）：
#   p <= z, p|N   : ρ=1  （仅 c≡0；c≡N/Q 与 c≡0 重合）
#   p <= z, p∤N   : ρ=2  （c≡0 与 c≡N/Q）
#   z < p <= u, p|Q : ρ=0
#   z < p <= u, p∤Q : ρ=1
#
# 用法：python l2prov2.py 8

import numpy as np
import sys
from math import log, exp, log as ln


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


def build(N):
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
    Qs = []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            Qs.append(a * int(b))
    return dict(N=N, z=z, LO=LO, HI=HI, nC=nC, Qs=np.array(sorted(set(Qs)), dtype=np.int64))


def run(N):
    d = build(N)
    N, z, LO, HI, nC, Qs = d['N'], d['z'], d['LO'], d['HI'], d['nC'], d['Qs']
    pz = primes_upto(z)
    Qmax = int(Qs.max())
    X = np.array([(HI // int(q)) - ((LO - 1) // int(q)) for q in Qs], dtype=float)
    ok = X > 0; Qs, X = Qs[ok], X[ok]

    lz_all = sum(ln(1.0 - (1 if N % int(p) == 0 else 2) / int(p)) for p in pz)
    lz1 = sum(ln(1.0 - 1.0 / int(p)) for p in pz)   # 若只按 rho=1 计

    print("=" * 108)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^{%.4f} SumX/|C|=%.3f"
          % (N, z, nC, len(Qs), Qmax, log(Qmax) / log(N), X.sum() / nC))
    print("  Pi_z(rho) = %.6f  [exp=%.4f]   Pi_z(rho=1) = %.6f  [exp=%.4f]"
          % (exp(lz_all), lz_all, exp(lz1), lz1))
    print("  纯尺度检验：SumX*Pi_z/|C| = %.4f （应约等于 l2opt2 的 alpha=0.20 行）"
          % (X.sum() * exp(lz_all) / nC))

    # 每个 Q 的素因子（只有两个）
    fac = []
    pr_small = primes_upto(int(np.sqrt(Qmax)) + 2)
    for Q in Qs:
        Q = int(Q); r = Q; f = []
        for p in pr_small:
            p = int(p)
            if p * p > r: break
            if r % p == 0:
                f.append(p)
                while r % p == 0: r //= p
        if r > 1: f.append(r)
        fac.append(f)

    print()
    print("  %-8s %-9s %-13s %-13s %-9s" % ("y0", "u_max", "SumBound/|C|", "vs 真值 1.54", "verdict"))
    UMAX = int(min(1e9, np.sqrt(X.max()))) + 2
    pr = primes_upto(UMAX)
    lpref = np.zeros(len(pr) + 1)
    for i, p in enumerate(pr):
        lpref[i + 1] = lpref[i] + ln(1.0 - 1.0 / int(p))
    for y0 in [100, 200, 300, 1000, 1e9]:
        tot = 0.0
        for i in range(len(Qs)):
            Q = int(Qs[i]); Xq = X[i]
            u = min(y0, np.sqrt(Xq))
            # 只取 z < p <= u
            js = np.searchsorted(pr, u, side='right')
            jz = np.searchsorted(pr, z, side='right')
            lp = lz_all + (lpref[js] - lpref[jz])
            for p in fac[i]:
                if p > z and p <= u:
                    lp -= ln(1.0 - 1.0 / p)
            tot += Xq * exp(lp)
        v = tot / nC
        print("  %-8.0f %-9.0f %-13.4f %-13s %-9s"
              % (y0, min(y0, np.sqrt(X.max())), v, "-", "PASS" if v <= 0.30 else "FAIL"))

    # 头部 + 尾部
    print()
    print("  头部(AP 主项) + 尾部(可证上界) / |C|：")
    y0 = 300
    Bnd = np.zeros(len(Qs))
    for i in range(len(Qs)):
        Q = int(Qs[i]); Xq = X[i]
        u = min(y0, np.sqrt(Xq))
        js = np.searchsorted(pr, u, side='right')
        jz = np.searchsorted(pr, z, side='right')
        lp = lz_all + (lpref[js] - lpref[jz])
        for p in fac[i]:
            if p > z and p <= u: lp -= ln(1.0 - 1.0 / p)
        Bnd[i] = Xq * exp(lp)
    print("  %-8s %-11s %-13s %-15s %-10s %-8s"
          % ("theta", "N^theta", "head/|C|", "tail(bound)/|C|", "total", "verdict"))
    for theta in [0.45, 0.50, 0.525, 0.55, 0.571, 0.60, 0.625, 0.6513]:
        cut = N ** theta
        m = Qs <= cut
        head = float(np.sum(nC / Qs[m].astype(float))) / nC
        tail = float(Bnd[~m].sum()) / nC
        v = head + tail
        print("  %-8.3f %-11.3e %-13.4f %-15.4f %-10.4f %-8s"
              % (theta, cut, head, tail, v, "PASS" if v <= 0.30 else "FAIL"))
    print()


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
