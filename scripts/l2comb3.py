"""
l2comb3.py —— 判定 l2comb.py 的 d_max 与真实 d_S 的差是否只来自重数重复计数

对每个 m∈C_N 精确分解出全部 >z 素因子（含重数），
(a) 按位置对 i<j 计数（l2comb.py 的写法）
(b) 按【不同乘积】计数（用 set 去重）
再与真实 sum_Q A_Q（用 Q 列表逐个整除校验）对照。

若 (b) == 真实值，(a) > 真实值，则 l2comb.py 的 d_max 是「含重数重复计数的上界」，
误差只来自重数，方向仍是上界。

用法：python l2comb3.py 7 8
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

    tot_pos = 0     # 按位置对
    tot_set = 0     # 按不同乘积
    for m in mm.tolist():
        f = bigfac(m, z, pm)
        r = len(f)
        pos = 0
        prod = set()
        for i in range(r):
            for j in range(i + 1, r):
                if f[i] * f[j] * f[j] < thr:
                    pos += 1
                    prod.add(f[i] * f[j])
        tot_pos += pos
        tot_set += len(prod)

    # 真实值：用 Q 列表逐个整除校验（与 l2theta3 同口径）
    Qs = set()
    pl = primes_upto(isqrt(2 * N // (3 * (z + 1))) + 4)
    pl = [p for p in pl if p > z]
    for i, a in enumerate(pl):
        for b in pl[i:]:
            if a * b * b >= thr:
                break
            Qs.add(a * b)
    Qs = sorted(Qs)
    TRUE = 0
    for Q in Qs:
        TRUE += int(np.count_nonzero(mm % Q == 0))

    print(f"\n=== N={N:.0e}  z={z}  nC={nC}  #Q={len(Qs)} ===")
    print(f"  真实 sum_A      = {TRUE:8d}   ({TRUE/nC:.6f} nC)")
    print(f"  去重乘积计数    = {tot_set:8d}   ({tot_set/nC:.6f} nC)   差 {tot_set-TRUE:+d}")
    print(f"  按位置对计数    = {tot_pos:8d}   ({tot_pos/nC:.6f} nC)   差 {tot_pos-TRUE:+d}")
    print(f"  重数造成的虚高  = {tot_pos-tot_set:+d}  ({(tot_pos-tot_set)/max(1,tot_set)*100:.2f}%)")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
