# l2split2.py —— 决定性计算：头部(AP主项) + 尾部(免费上界) 是否 <= 0.30|C|
#
#   判据：  Σ_{Q<=N^θ} E^zero_Q  +  Σ_{Q>N^θ} F_Q(y)  <=  0.30·|C|
#   其中   E^zero_Q = [a∤N 且 b∤N] · |C|/Q      （BFI 级别 AP 已证，见文档 §十四）
#          F_Q(y)   = #{c : Qc∈[LO,HI], c z-粗糙, N-Qc y-粗糙}   （严格上界，零 AP 输入）
#
# 口径已由 l2truth.py 三重核对钉死：
#   |C|=495835, ΣA/|C|=0.157571 (两条独立路径一致)
#
# 用法：python l2split2.py 8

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
    Qs, Qa, Qb = [], [], []
    for a in pp[(pp > z) & (pp <= Yc)]:
        a = int(a)
        Bm = int((2.0 * N / (3.0 * a)) ** 0.5)
        if Bm < a: continue
        for b in pp[(pp >= a) & (pp <= Bm)]:
            b = int(b); Qs.append(a * b); Qa.append(a); Qb.append(b)
    o = np.argsort(np.array(Qs))
    return dict(N=N, z=z, LO=LO, HI=HI, Cm=Cm, nC=nC,
                Qs=np.array(Qs)[o], Qa=np.array(Qa)[o], Qb=np.array(Qb)[o])


def F_one(d, y, Q):
    N, LO, HI, z = d['N'], d['LO'], d['HI'], d['z']
    Q = int(Q)
    c1 = (LO + Q - 1) // Q; c2 = HI // Q
    if c2 < c1: return 0
    ok = np.ones(c2 - c1 + 1, dtype=bool)
    for p in d['pz']:
        p = int(p); st = (-c1) % p
        if st < len(ok): ok[st::p] = False
    if y:
        for p in d['py']:
            p = int(p)
            if Q % p == 0: continue
            r = (N % p) * pow(Q % p, p - 2, p) % p
            st = (r - c1) % p
            if st < len(ok): ok[st::p] = False
    return int(ok.sum())


def run(N):
    d = build(N)
    N, z, nC, Qs, Qa, Qb = d['N'], d['z'], d['nC'], d['Qs'], d['Qa'], d['Qb']
    d['pz'] = primes_upto(z)
    Qmax = int(Qs.max())
    print("=" * 112)
    print("N=%.0e z=%d |C|=%d #Q=%d Qmax=%d=N^{%.4f}"
          % (N, z, nC, len(Qs), Qmax, log(Qmax) / log(N)))
    Ez = np.where((N % Qa == 0) | (N % Qb == 0), 0.0, nC / Qs.astype(float))
    print("  参考：E^zero 总和/|C| = %.6f；A 总和/|C| = 0.157571 (1e8)" % (Ez.sum() / nC))
    print()

    ys = [None, 100, 200, 300, 500, 1000, 3000, 10000]
    Fm = {}
    for y in ys:
        d['py'] = primes_upto(y) if y else np.zeros(0, dtype=np.int64)
        Fm[y] = np.array([F_one(d, y, Q) for Q in Qs], dtype=np.int64)

    print("  头部(AP主项)+尾部(免费界) / |C|  vs 门槛 0.30")
    print("  %-7s %-8s" % ("theta", "N^theta")
          + "".join("%-9s" % ("y=%s" % (y if y else "z")) for y in ys))
    best = None
    for theta in [0.50, 0.525, 0.55, 0.575, 0.60, 0.625, 0.65, 0.675, 0.70]:
        cut = N ** theta
        head = Ez[Qs <= cut].sum() / nC
        row = ""
        for y in ys:
            tail = Fm[y][Qs > cut].sum() / nC
            v = head + tail
            row += "%-9.4f" % v
            if v <= 0.30 and best is None:
                best = (theta, y, v)
        print("  %-7.3f %-8d%s" % (theta, int(cut), row))
    print()
    if best:
        print("  最省水平：theta=%.3f (N^theta=%.3e), y=%s, 合计=%.4f  [PASS]"
              % (best[0], N ** best[0], best[1] if best[1] else "z(无)", best[2]))
    else:
        print("  所有组合均 FAIL")
    # 同时给出纯免费（theta=0）与纯AP（y 极限）两端
    print()
    print("  端点：纯免费 theta=0, y=200  -> %.4f" % (Fm[200].sum() / nC))
    print("        纯AP   theta=0.6513    -> %.4f" % (Ez[Qs <= Qmax].sum() / nC))


if __name__ == "__main__":
    for a in sys.argv[1:] or ["8"]:
        run(10 ** int(a))
