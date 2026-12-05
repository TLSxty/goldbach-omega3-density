# weak4.py —— r5 预算的正确口径（窗口 m >= Q*b），N=1e7/1e8/1e9
#
# 对每个 Q = ab（a<=b 素数, a,b > z, a*b*b < 2N/3）：
#   S_Q  = { m in C : m >= Q*b }             （(a,b) 可成为 m 的最小两个素因子的必要条件）
#   mcnt = |S_Q|
#   cnt  = #{ m in S_Q : m = 0 (mod Q) }      （若 N-m 是素数，则 m=Q*c 与 N-m 构成一对）
#   main = mcnt / phi(Q)
#   dev  = cnt - main
#
# 预算：  Sum main/|C| + Sum|dev|/|C| <= 0.30
#
# 索引约定：位置 i 对应 m = LO + i，Cm 是长度 LEN 的布尔数组。
#
# 用法: python weak4.py <N>

import numpy as np
import sys
import time
from math import isqrt


def seg_sieve(a, b, primes):
    n = b - a + 1
    res = np.ones(n, dtype=bool)
    for p in primes:
        if p * p > b:
            break
        st = (-a) % p
        if st < n:
            res[st::p] = False
    return res


def prime_list(limit):
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= limit:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return np.nonzero(s)[0]


def run(N):
    t0 = time.time()
    z = int(round(N ** 0.2))
    LO = N // 3 + 1
    HI = 2 * N // 3
    LEN = HI - LO + 1

    ROOT = isqrt(HI) + 1
    sp = prime_list(ROOT)

    pv = seg_sieve(N - HI, N - LO, sp)[::-1]
    rough = seg_sieve(LO, HI, sp[sp <= z])
    Cm = pv & rough
    nC = int(Cm.sum())
    print("N=%d z=%d |C|=%d  (%.1fs)" % (N, z, nC, time.time() - t0))
    sys.stdout.flush()

    pref = np.zeros(LEN + 1, dtype=np.int64)
    np.cumsum(Cm, out=pref[1:])

    AMAX = int((2 * N / 3) ** (1.0 / 3)) + 5
    A = sp[(sp > z) & (sp <= AMAX)]
    BMAX = int((2 * N / (3.0 * (z + 1))) ** 0.5) + 5
    Bp = sp[(sp > z) & (sp <= BMAX)]

    tot_main = 0.0
    tot_abs = 0.0
    tot_sq = 0.0
    tot_dev = 0.0
    npair = 0
    rows = []

    for a in A:
        for b in Bp:
            if b < a:
                continue
            Q = int(a) * int(b)
            if Q * int(b) >= (2 * N) // 3:
                continue
            i0 = Q * int(b) - LO
            if i0 < 0:
                i0 = 0
            if i0 >= LEN:
                continue
            mcnt = int(pref[LEN] - pref[i0])
            if mcnt == 0:
                continue
            st = (-LO) % Q
            istart = i0 + ((st - i0) % Q)
            if istart < LEN:
                # 在 [istart, LEN) 上以步长 Q 求和：用分组前缀无法直接做，
                # 但 pos 序列是等差，逐项求和次数为 LEN/Q，可用 searchsorted 批量取
                idxs = np.arange(istart, LEN, Q)
                cnt = int(Cm[idxs].sum())
            else:
                cnt = 0
            phi = (int(a) - 1) * (int(b) - 1)
            main = mcnt / float(phi)
            dev = cnt - main
            tot_main += main / nC
            tot_abs += abs(dev) / nC
            tot_sq += dev * dev
            tot_dev += dev / nC
            npair += 1
            rows.append((np.log(Q) / np.log(N), main / nC, abs(dev) / nC, dev / nC))

    print("  pairs = %d   (%.1fs)" % (npair, time.time() - t0))
    print("  Sum main /|C|      = %.6f" % tot_main)
    print("  Sum|dev| /|C|      = %.6f" % tot_abs)
    print("  Sum dev  /|C|      = %.6f" % tot_dev)
    print("  Sum dev^2          = %.1f" % tot_sq)
    print("  main + Sum|dev|    = %.6f   (门槛 0.30)" % (tot_main + tot_abs))
    print("  允许 Sum|dev|      = %.6f" % (0.30 - tot_main))
    print("  余量倍数           = %.2f x" % ((0.30 - tot_main) / max(tot_abs, 1e-12)))
    print("  sqrt(2Sum dev^2)/|C| = %.6f  (Poisson 参照)" % (np.sqrt(2 * tot_sq) / nC))
    print("")

    rows.sort()
    print("  theta 带       对数   sum main   sum|dev|    sum dev")
    edges = [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        sel = [r for r in rows if lo < r[0] <= hi]
        if not sel:
            continue
        print("  (%.2f,%.2f]%9d %10.6f %10.6f %10.6f"
              % (lo, hi, len(sel),
                 sum(r[1] for r in sel), sum(r[2] for r in sel), sum(r[3] for r in sel)))
    print("  total %.1fs" % (time.time() - t0))


def main():
    for e in (sys.argv[1:] or ["8"]):
        run(10 ** int(e))


if __name__ == "__main__":
    main()
