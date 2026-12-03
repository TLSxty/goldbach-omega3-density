# weak2.py —— C 的弱 AP 偏差标度检验（N=1e8 / 1e9 通用，分段筛，零抽样）
#
# C = { m in [N/3+1, 2N/3] : minFac(m) > z,  N-m 是素数 },   z = round(N^0.2)
#
# 对 d 满足 Omega(d) <= KMAX 且所有素因子 > z（Bharadwaj-Rodgers 弱化水平
# 定义所要求的模数类）统计：
#   SumNd  = sum_d #{m in C : d | m} / |C|
#   SumExp = sum_d |C|/phi(d)        / |C|
#   SumAbs = sum_d |#{m in C : d|m} - |C|/phi(d)| / |C|
#   ratio  = mean_d |dev_d| / sqrt(E_d)      Poisson 参照 sqrt(2/pi) = 0.798
#
# N = 10^k 的素因子只有 2 和 5，都 < z(=40..63)，故 (d,N)=1 恒成立，
# g(d) = 1/phi(d) 是精确期望，不需要 CRT 修正。
#
# 分段筛的镜像关系：m = LO+i 要求 isprime(N-LO-i)，而 N-LO-i 取值落在
# [N-HI, N-LO]，与 [LO,HI] 等长，故 pv = seg_sieve(N-HI, N-LO)[::-1]。
#
# 用法:  python weak2.py <N> [CMAX] [KMAX]

import numpy as np
import sys
import math
import time
from math import isqrt


def seg_sieve(a, b, primes):
    """返回长度 b-a+1 的 bool 数组，True 表示 a+i 是素数。"""
    n = b - a + 1
    res = np.ones(n, dtype=bool)
    for p in primes:
        if p * p > b:
            break
        st = (-a) % p
        res[st::p] = False
    return res


def prime_list(limit):
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(limit) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 8
    CMAX = float(sys.argv[2]) if len(sys.argv) > 2 else 0.72
    KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 2

    t0 = time.time()
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    DMAX = int(N ** CMAX)
    print("N=%-12d z=%-4d LO=%-11d HI=%-11d DMAX=N^%.2f=%d KMAX=%d"
          % (N, z, LO, HI, CMAX, DMAX, KMAX))
    sys.stdout.flush()

    ROOT = isqrt(HI) + 1
    sp = prime_list(ROOT)
    print("  primes <= %d : %d   (%.1fs)" % (ROOT, len(sp), time.time() - t0))
    sys.stdout.flush()

    pv = seg_sieve(N - HI, N - LO, sp)[::-1]
    rough = seg_sieve(LO, HI, sp[sp <= z])
    C = pv & rough
    del pv
    del rough
    nC = int(C.sum())
    print("  |C| = %d    (锚点: 1e8->495835, 1e9->3870194)   (%.1fs)"
          % (nC, time.time() - t0))
    sys.stdout.flush()
    if nC == 0:
        print("  ERROR: |C| = 0")
        return

    LIM = max(ROOT, DMAX)
    prd = prime_list(LIM)
    prd = prd[prd > z]

    ds = []
    phis = []
    oms = []
    pa = []
    qa = []

    if KMAX >= 1:
        sel = prd[prd <= DMAX]
        ds.append(sel.astype(np.int64))
        phis.append((sel - 1).astype(np.float64))
        oms.append(np.ones(len(sel), dtype=np.int8))
        pa.append(sel.astype(np.int64))
        qa.append(np.ones(len(sel), dtype=np.int64))

    if KMAX >= 2:
        for p in prd:
            if p * p > DMAX:
                break
            hi = DMAX // p
            j0 = int(np.searchsorted(prd, p))
            j1 = int(np.searchsorted(prd, hi, side='right'))
            if j1 <= j0:
                continue
            qs = prd[j0:j1]
            ds.append((qs * int(p)).astype(np.int64))
            phis.append(((int(p) - 1) * (qs - 1)).astype(np.float64))
            oms.append(np.full(j1 - j0, 2, dtype=np.int8))
            pa.append(np.full(j1 - j0, int(p), dtype=np.int64))
            qa.append(qs.astype(np.int64))

    dd = np.concatenate(ds)
    pp = np.concatenate(phis)
    om = np.concatenate(oms)
    ap = np.concatenate(pa)
    aq = np.concatenate(qa)
    print("  #d = %d  (Omega1=%d, Omega2=%d)   (%.1fs)"
          % (len(dd), int((om == 1).sum()), int((om == 2).sum()), time.time() - t0))
    sys.stdout.flush()

    cnts = np.empty(len(dd), dtype=np.int64)
    for i in range(len(dd)):
        d = int(dd[i])
        st = (-LO) % d
        cnts[i] = int(C[st::d].sum())
    print("  counting done   (%.1fs)" % (time.time() - t0))
    sys.stdout.flush()

    th = np.log(dd.astype(np.float64)) / math.log(float(N))
    E = nC / pp
    dev = cnts.astype(np.float64) - E
    ab = np.abs(dev)
    rat = ab / np.sqrt(E)

    print("")
    print("  Poisson 参照 sqrt(2/pi) = %.4f" % math.sqrt(2.0 / math.pi))
    print("     c        #d      SumNd/nC   SumExp/nC  SumAbsDev/nC   mean|dev|/sqrt(E)")
    for c in [0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.68, 0.70, 0.72]:
        if c > CMAX + 1e-9:
            continue
        m = th <= c + 1e-12
        k = int(m.sum())
        if k == 0:
            continue
        print("  %6.3f %9d %11.4f %11.4f %12.5f %14.3f"
              % (c, k, cnts[m].sum() / nC, E[m].sum() / nC,
                 ab[m].sum() / nC, rat[m].mean()))

    print("")
    print("  --- 按 Omega(d) 分 ---")
    for o in (1, 2):
        m0 = om == o
        if not m0.any():
            continue
        print("  Omega(d)=%d :" % o)
        for c in [0.30, 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.72]:
            if c > CMAX + 1e-9:
                continue
            m = m0 & (th <= c + 1e-12)
            k = int(m.sum())
            if k == 0:
                continue
            print("    c=%5.3f #d=%8d  SumNd=%9.4f  SumExp=%9.4f  SumAbs=%9.5f  ratio=%7.3f"
                  % (c, k, cnts[m].sum() / nC, E[m].sum() / nC,
                     ab[m].sum() / nC, rat[m].mean()))

    m2 = om == 2
    if m2.any():
        r5 = m2 & ((aq * aq) <= (2 * N // 3) // np.maximum(ap, 1))
        if r5.any():
            print("")
            print("  --- r5 实际用到的模数 Q=ab (a<=b, ab^2 < 2N/3) ---")
            for c in [0.50, 0.55, 0.60, 0.65, 0.70, 0.72]:
                if c > CMAX + 1e-9:
                    continue
                m = r5 & (th <= c + 1e-12)
                k = int(m.sum())
                if k == 0:
                    continue
                print("    c=%5.3f #Q=%7d  SumNd=%9.4f  SumExp=%9.4f  SumAbs=%9.5f  ratio=%7.3f"
                      % (c, k, cnts[m].sum() / nC, E[m].sum() / nC,
                         ab[m].sum() / nC, rat[m].mean()))

    print("")
    print("  total time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
