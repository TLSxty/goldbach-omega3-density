# -*- coding: utf-8 -*-
# 12-可检验命题-单文件自包含.md §七 的验证骨架（自动抽出，保持与文档一致）
# 运行： python _skeleton_check.py 8     # 8 表示 N = 1e8
import numpy as np, sys
N = 10 ** int(sys.argv[1] if len(sys.argv) > 1 else 8)
z = int(round(N ** 0.2)); LO, HI = N // 3 + 1, 2 * N // 3

def sieve(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = False
    return s

def primes_upto(n):
    return np.nonzero(sieve(int(n)))[0].astype(np.int64)

isp  = sieve(HI)                                   # N-m 是素数 <=> isp[N-m]
rghv = np.ones(HI + 1, bool); rghv[0] = False      # m 是 z-粗糙
for p in primes_upto(z): rghv[int(p)::int(p)] = False
mv = np.arange(LO, HI + 1, dtype=np.int64)
C  = rghv[mv] & isp[N - mv]
nC = int(C.sum())

Y    = int((2 * N / 3) ** (1/3)) + 1
BMAX = int((2 * N / (3 * (z + 1))) ** 0.5) + 2
pp   = primes_upto(BMAX)
sA = sE = sA2 = sE2 = sAE = 0.0; nq = 0
for a in pp[(pp > z) & (pp <= Y)]:
    for b in pp[(pp >= a) & (pp <= int((2 * N / (3 * int(a))) ** 0.5))]:
        Q = int(a) * int(b); st = (-LO) % Q
        A = int(C[st::Q].sum()) if st < len(C) else 0
        E = nC / float(Q)
        sA += A; sE += E; sA2 += A * A; sE2 += E * E; sAE += A * E; nq += 1

# ΣD² = ΣA² - 2ΣAE + ΣE²   （精确恒等式）
sD2 = sA2 - 2 * sAE + sE2
# δ_need 由 ΣD² ≤ (0.30|C| - ΣE)²/nq 反解，换到 δ 记号：
#   (1+δ)ΣE² + 2ΣAE - ΣA² ≤ (0.30|C|-ΣE)²/nq
dmeas = sA2 / sE2 - 1.0
dneed = ((0.30 * nC - sE) ** 2 / nq + 2 * sAE - sA2) / sE2
print("|C|=%d #Q=%d" % (nC, nq))
print("sumA/|C|=%.6f  sumE/|C|=%.6f" % (sA / nC, sE / nC))
print("sumD2/|C|=%.6f   (identity check: %.3e)"
      % (sD2 / nC, sD2 - (sA2 - 2 * sAE + sE2)))
print("delta_meas=%.6f  delta_need=%.6f  headroom=%.4fx"
      % (dmeas, dneed, dneed / dmeas))
anchor = {7: 62748, 8: 495835, 9: 3870194}[int(sys.argv[1])]
print("anchor ok" if nC == anchor else "ANCHOR MISMATCH exp=%d" % anchor)
