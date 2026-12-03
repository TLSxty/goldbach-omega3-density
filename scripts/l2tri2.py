"""
l2tri2.py —— 验证 Omega_z = 3 时的【精确】d_S 公式

设 m = q1 q2 q3（q1<=q2<=q3，均 >z），t := (2N/3)/m ∈ (1,2)（因 m ∈ (N/3, 2N/3)）。
对 (i,j) 对，Q=q_i q_j 合格 ⟺ q_i q_j^2 < 2N/3 ⟺ q_j/q_i < t/q_k·... 直接算：
    (1,2): q1q2^2 = m·q2/q3 ≤ m < 2N/3   ⟹ 恒合格
    (1,3): q1q3^2 = m·q3/q2 < 2N/3       ⟺ q3/q2 < t
    (2,3): q2q3^2 = m·q3/q1 < 2N/3       ⟺ q3/q1 < t
故  d_S(m) = 1 + [q3 < t·q2] + [q3 < t·q1]  （精确）。

由 t < 2 得【可证上界】: d_S(m) ≤ 1 + [q3 < 2q2] + [q3 < 2q1] ≤ 3。

本脚本同时验证精确式与上界式。

用法：python l2tri2.py 7 8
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

    n3 = 0
    mism_exact = 0
    viol_bound = 0
    s_exact = 0
    s_bound = 0
    a2 = a1 = 0
    for m in mm.tolist():
        f = bigfac(m, z, pm)
        if len(f) != 3:
            continue
        n3 += 1
        q1, q2, q3 = f
        t = thr / m
        ex = 1 + (1 if q3 < t * q2 else 0) + (1 if q3 < t * q1 else 0)
        bd = 1 + (1 if q3 < 2 * q2 else 0) + (1 if q3 < 2 * q1 else 0)
        prod = set()
        for i in range(3):
            for j in range(i + 1, 3):
                if f[i] * f[j] * f[j] < thr:
                    prod.add(f[i] * f[j])
        if len(prod) != ex:
            mism_exact += 1
        if bd < len(prod):
            viol_bound += 1
        s_exact += len(prod)
        s_bound += bd
        if q3 < 2 * q2:
            a2 += 1
        if q3 < 2 * q1:
            a1 += 1

    print(f"\n=== N={N:.0e}  z={z}  nC={nC}  Omega=3 = {n3} ({n3/nC:.6f} nC) ===")
    print(f"  精确式不符: {mism_exact}（应为 0）")
    print(f"  上界式被违反: {viol_bound}（应为 0）")
    print(f"  sum d_S(精确) / nC = {s_exact/nC:.6f}")
    print(f"  sum d_S(上界) / nC = {s_bound/nC:.6f}   平均 {s_bound/n3:.4f}")
    print(f"  #{'{q3<2q2}'} = {a2} ({a2/n3:.4f} of Omega=3, {a2/nC:.6f} nC)")
    print(f"  #{'{q3<2q1}'} = {a1} ({a1/n3:.4f} of Omega=3, {a1/nC:.6f} nC)")
    print(f"  组合上界 = N3 + A + B + 6*N4 ；若 N4/nC=0.0039 则总量 "
          f"≈ {(n3 + a2 + a1)/nC + 6*0.0039:.4f}")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
