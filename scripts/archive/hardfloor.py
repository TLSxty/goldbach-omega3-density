# 全量（不抽样）验证「硬底」：Σ_Q (exact_Q + leak_Q) / |C| 到底是多少
#
# exact_Q = #{c in [clo,B] : c 素, N-Qc 素}
# sup_Q   = #{c in [clo,B] : c 素, N-Qc 无 <= y 的素因子},  y = floor(sqrt(B))+1
# leak_Q  = sup_Q - exact_Q
#
# 硬底 := Σ_Q sup_Q / |C|   ——  任何只筛到 y 的方法都不可能低于这个数
# （因为 leak 那类数在所有 <= y 的素数上都通得过筛）

import numpy as np
import sys
from math import isqrt

def sieve(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i * i::i] = False
    return s

def run(N):
    z = int(round(N ** 0.2))
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve(HI)
    R = isqrt(HI) + 1
    spf = np.zeros(HI + 1, dtype=np.int32)
    for p in np.nonzero(isp[:R + 1])[0]:
        if p < 2: continue
        sl = spf[p::p]; sl[sl == 0] = p

    idx = np.arange(LO, HI + 1)
    C = isp[N - idx] & ((spf[LO:HI + 1] == 0) | (spf[LO:HI + 1] > z))
    nC = int(C.sum())
    Cidx = np.nonzero(C)[0]
    print("N=%d z=%d |C|=%d" % (N, z, nC))

    plist = lambda n: np.nonzero(isp[2:int(n) + 1])[0]
    AMAX = int((2 * N / 3) ** (1 / 3)) + 5
    BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 5
    A = plist(AMAX); A = A[A > z]
    Bp = plist(BMAX); Bp = Bp[Bp > z]

    tot_exact = tot_sup = 0.0
    pairs = 0
    detail = []
    for a in A:
        for b in Bp:
            if b < a: continue
            Q = int(a) * int(b)
            if Q * b >= 2 * N // 3: continue
            B = (2 * N // 3) // Q
            clo = max(int(b), N // (3 * Q) + 1)
            if clo > B: continue
            X = B - clo + 1
            # 判 N-Qc 素性所需的最大筛水平（p 侧可用的最紧筛）
            y = isqrt(2 * N // 3) + 1
            cc = np.arange(clo, B + 1, dtype=np.int64)
            pc = cc[isp[cc]]
            if pc.size == 0: continue
            mm = (N - Q * pc).astype(np.int64)
            ispr = isp[mm]
            ex = int(ispr.sum())
            # 完全分解，判断是否所有素因子 > y
            u = mm[~ispr].copy()
            ok = np.ones(u.size, dtype=bool)
            t = u.copy()
            guard = 0
            while True:
                alive = t > 1
                if not alive.any() or guard > 40: break
                guard += 1
                p = spf[t].astype(np.int64)
                p[p == 0] = t[p == 0]
                d = alive & (p <= y)
                ok &= ~d
                t = np.where(alive & ~d, t // np.maximum(p, 1), t)
            leak = int(ok.sum())
            tot_exact += ex; tot_sup += ex + leak
            pairs += 1
            detail.append((np.log(Q) / np.log(N), X, ex, ex + leak))

    print("pairs=%d" % pairs)
    print("Σexact/|C|      = %.6f" % (tot_exact / nC))
    print("Σsup(y)/|C|     = %.6f   <-- 硬底" % (tot_sup / nC))
    print("leak/exact      = %.4f" % ((tot_sup - tot_exact) / max(tot_exact, 1)))
    print("硬底 vs 门槛 0.30 : %+.4f  (%.2f%%)"
          % (tot_sup / nC - 0.30, 100 * (tot_sup / nC / 0.30 - 1)))
    print("\n%-14s %8s %10s %10s %10s" % ("theta", "pairs", "X", "exact", "sup"))
    edges = [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = [d for d in detail if lo < d[0] <= hi]
        if not sel: continue
        print("(%.2f,%.2f]  %8d %10d %10.6f %10.6f"
              % (lo, hi, len(sel), sum(d[1] for d in sel),
                 sum(d[2] for d in sel) / nC, sum(d[3] for d in sel) / nC))

for e in sys.argv[1:] or ["8"]:
    run(10 ** int(e))
