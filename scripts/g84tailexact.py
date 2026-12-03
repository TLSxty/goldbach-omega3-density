"""精确尾巴 C(D) = sum_m #{d | g_m : d > D} 及其候选解析上界（e=7 全枚举）。

关键恒等式：C(D) = sum_{d>D, d|P(z)} A_d  （精确相等）
尾部要证：N3*S(D) + sum_{d<=D}|E_d| + C(D) <= 0.30|C|
其中 D=z 时 sum_{d<=z}|E_d| 是定理（引理 B'）。

本脚本给出：
  C(D)、#{m : g_m > D}、sum_{m:g_m>D} tau(g_m)、sum_{m} #{d|g_m : d <= Y}（递归上界）
用于判断哪条可证上界能落进预算。
"""
import sys
import numpy as np
from math import isqrt


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def run(e):
    N = 10 ** e
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo = N // 3 + 1
    hi = 2 * N // 3
    LEN = hi - lo + 1
    print(f"=== N=10^{e}  z={z}  LEN={LEN} ===")

    sm = primes_upto(z)

    # ---------- Omega(m) 与 m 的 z-粗糙性 ----------
    m = np.arange(lo, hi + 1, dtype=np.int64)
    rem = m.copy()
    om = np.zeros(LEN, dtype=np.int64)
    touched = np.zeros(LEN, dtype=bool)
    for p in sm:
        pp = int(p)
        hit = np.nonzero(rem % pp == 0)[0]
        touched[hit] = True
        while hit.size:
            rem[hit] //= pp
            om[hit] += 1
            hit = hit[rem[hit] % pp == 0]
    big = primes_upto(isqrt(hi) + 1)
    big = big[big > z]
    for p in big:
        pp = int(p)
        hit = np.nonzero(rem % pp == 0)[0]
        while hit.size:
            rem[hit] //= pp
            om[hit] += 1
            hit = hit[rem[hit] % pp == 0]
    om += (rem > 1)

    rough = ~touched
    ind3 = rough & (om == 3)
    N3 = int(ind3.sum())
    print(f"|I_z|={int(rough.sum())}  N3={N3}  N4={int((rough & (om == 4)).sum())}")

    # ---------- g_m = (N-m) 的 z-光滑部分 ----------
    nm = N - m
    r2 = nm.copy()
    gp = np.ones(LEN, dtype=np.int64)
    for p in sm:
        pp = int(p)
        hit = np.nonzero(r2 % pp == 0)[0]
        while hit.size:
            r2[hit] //= pp
            gp[hit] *= pp
            hit = hit[r2[hit] % pp == 0]

    # ---------- 逐 m 枚举 g_m 的除子 ----------
    Ds = [z, 2 * z, int(N ** 0.25), int(N ** 0.2857), int(N ** 0.30),
          int(N ** 0.3435), z * z, int(N ** 0.40), int(N ** 0.45),
          isqrt(N), int(N ** 0.60)]
    print("D 列表:", Ds)
    C = {D: 0 for D in Ds}          # #{d|g_m : d > D} 之和  = C(D)
    Le = {D: 0 for D in Ds}         # #{d|g_m : d <= D} 之和
    cntg = {D: 0 for D in Ds}       # #{m : g_m > D}
    sumtau = 0
    sum2w = 0
    n_gpos = 0
    idx = np.nonzero(ind3)[0]
    small = [int(p) for p in sm]
    for i in idx:
        g = int(gp[i])
        fac = []
        x = g
        for p in small:
            if p * p > x:
                break
            if x % p == 0:
                ee = 0
                while x % p == 0:
                    x //= p
                    ee += 1
                fac.append((p, ee))
        if x > 1:
            fac.append((x, 1))
        ds = [1]
        for p, ee in fac:
            ds = [d * (p ** k) for d in ds for k in range(ee + 1)]
        t = len(ds)
        # 只有平方自由 d 才出现在 Mobius 和里：mu(d)=0 否则
        dsq = [d for d in ds if all((d // q) % q != 0 for q, _ in fac)]
        tq = len(dsq)
        sumtau += t
        sum2w += 1 << len(fac)
        if g > 1:
            n_gpos += 1
        for D in Ds:
            gt = sum(1 for d in dsq if d > D)
            C[D] += gt
            Le[D] += (tq - gt)
            if g > D:
                cntg[D] += 1

    print(f"m3 个数={len(idx)}  g_m>1 的={n_gpos}  sum tau(g_m)={sumtau}  sum 2^omega={sum2w}")
    print()
    print(f"{'D':>10} {'theta':>7} {'C(D)':>10} {'#{g_m>D}':>10} {'Le(D)':>10} {'C/cntg':>8}")
    for D in Ds:
        th = np.log(D) / np.log(N)
        r = C[D] / max(cntg[D], 1)
        print(f"{D:>10} {th:>7.4f} {C[D]:>10} {cntg[D]:>10} {Le[D]:>10} {r:>8.3f}")

    # 预算
    V1 = 1.0
    for p in sm:
        pp = int(p)
        if N % pp == 0:
            continue
        V1 *= (1.0 - 1.0 / (pp - 1))
    Csize = int(round(float(rough.sum()) * V1))
    print()
    print(f"V1={V1:.6f}  N3*V1={N3*V1:.1f}  |C|~={Csize}  0.30|C|={0.30*Csize:.1f}  "
          f"预算(0.30|C|-N3*V1)={0.30*Csize - N3*V1:.1f}")
    print()
    print(f"{'D':>10} {'C(D)':>10} {'vs 预算':>10}")
    for D in Ds:
        print(f"{D:>10} {C[D]:>10} {C[D]/(0.30*Csize - N3*V1):>10.3f}")


if __name__ == "__main__":
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
