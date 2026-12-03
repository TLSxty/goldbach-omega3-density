"""
l2comb4.py —— 按 Omega_z 分档的 d_S 精确统计（用于判定 B3 是否真的是上界）

对每个 m∈C_N：
  - 分解出 >z 素因子（含重数）
  - 精确算 d_S(m) = #{不同乘积 Q=q_i q_j (i<j) : q_i q_j^2 < 2N/3}
  - 按 Omega_z(m) 归档，输出 sum d_S、均值、max

用法：python l2comb4.py 7 8
"""
import sys
from math import isqrt
import numpy as np

sys.path.insert(0, r"D:\goldbach")
from l2theta3 import primes_upto  # noqa: E402


def build(N):
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    LO, HI = N // 3 + 1, 2 * N // 3
    s = np.ones(HI + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(HI) + 1):
        if s[p]:
            s[p * p::p] = False
    mv = np.arange(LO, HI + 1)
    rgh = np.ones(mv.size, bool)
    for p in primes_upto(z):
        rgh[mv % p == 0] = False
    C = rgh & s[N - mv]
    return dict(N=N, z=z, nC=int(C.sum()), mm=mv[C])


def bigfac(m, z, pm):
    out = []
    x = m
    for p in pm:
        if p <= z:
            continue
        if p * p > x:
            break
        while x % p == 0:
            out.append(p)
            x //= p
    if x > 1:
        out.append(x)
    return sorted(out)


def run(N):
    d = build(N)
    z, nC, mm = d["z"], d["nC"], d["mm"]
    pm = primes_upto(int((2 * N / 3) ** 0.5) + 2)
    thr = 2.0 * N / 3.0

    agg = {}   # om -> [count, sum_d, max_d]
    for m in mm.tolist():
        f = bigfac(m, z, pm)
        r = len(f)
        prod = set()
        for i in range(r):
            for j in range(i + 1, r):
                if f[i] * f[j] * f[j] < thr:
                    prod.add(f[i] * f[j])
        ds = len(prod)
        a = agg.setdefault(r, [0, 0, 0])
        a[0] += 1
        a[1] += ds
        a[2] = max(a[2], ds)

    print(f"\n=== N={N:.0e}  z={z}  nC={nC} ===")
    print(f"  {'Omega':>5} {'count':>9} {'share':>8} {'sum_dS':>9} "
          f"{'dS/nC':>9} {'mean_dS':>8} {'max_dS':>7}")
    tot = 0
    for om in sorted(agg):
        c, sd, mx = agg[om]
        tot += sd
        print(f"  {om:>5} {c:>9} {c/nC:>8.4f} {sd:>9} {sd/nC:>9.6f} "
              f"{sd/c:>8.3f} {mx:>7}")
    print(f"  {'合计':>5} {'':>9} {'':>8} {tot:>9} {tot/nC:>9.6f}")

    # 判定：若 d_S 在 Omega=3 恒等于 1，则 B3 成立
    a3 = agg.get(3, [0, 0, 0])
    a4 = agg.get(4, [0, 0, 0])
    print(f"\n  若 B3 成立（d_S=1 当 Omega=3，d_S=6 当 Omega=4）:")
    b3 = a3[0] * 1 + a4[0] * 6
    print(f"    B3 = {b3} = {b3/nC:.6f} nC   实际 sum_dS = {tot} = {tot/nC:.6f} nC")
    print(f"    B3 是否 >= 实际: {'是（是上界）' if b3 >= tot else '否（不是上界！）'}")
    print(f"    Omega=3 的 max d_S = {a3[2]}（若 >1 则 B3 在 Omega=3 段无效）")
    print(f"    Omega=4 的 max d_S = {a4[2]}")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
