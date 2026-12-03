"""
l2chk.py —— 校验「c z-粗糙 且 c ≤ X < z² ⟹ c ∈ {1} ∪ 素数」这一前提是否被误用

l2final3.py 的 B 区用 U = 1 + pi(c2) - pi(c1-1) 作为 A_Q 的上界，
其正当理由是「c ≤ z² 时 c 为 z-粗糙 ⟹ c=1 或 c 为素数」。
但 B 区的定义是【区间长度 X < z²】，而端点 c2 = floor(2N/(3Q)) 可能远大于 z²。
本脚本检查：B 区内是否存在 c 既是 z-粗糙、又是合数、且 N-Qc 为素数，
并统计 U < A 的 Q 有多少个。

用法：python l2chk.py 8
"""
import sys
from math import isqrt
import numpy as np

sys.path.insert(0, r"D:\goldbach")
from l2theta3 import primes_upto  # noqa: E402


def run(N):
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
    nC = int(C.sum())
    LOv, HIv = LO, HI

    pl = [p for p in primes_upto(isqrt(2 * N // (3 * (z + 1))) + 4) if p > z]
    Qs = []
    for i, a in enumerate(pl):
        for b in pl[i:]:
            if a * b * b >= 2.0 * N / 3:
                break
            Qs.append(a * b)
    Qs.sort()

    spi = np.cumsum(s)
    bad = 0
    tot = 0
    worst = []
    for Q in Qs:
        c1 = (LOv + Q - 1) // Q
        c2 = HIv // Q
        X = c2 - c1 + 1
        if X >= z * z:
            continue
        tot += 1
        A = int(C[(-LOv) % Q::Q].sum())
        U = 1 + int(spi[c2]) - int(spi[c1 - 1])
        if U < A:
            bad += 1
            if len(worst) < 10:
                worst.append((Q, X, c2, A, U))
    print(f"\n=== N={N:.0e} z={z} nC={nC}  B区 Q 数 = {tot} ===")
    print(f"  U = 1+pi(c2)-pi(c1-1) < A 的 Q 个数: {bad}")
    for w in worst:
        print(f"    Q={w[0]} X={w[1]} c2={w[2]} A={w[3]} U={w[4]}")

    # 直接统计：B 区里 c 复合且 z-粗糙、N-Qc 素数的实例数
    cnt_comp = 0
    ex = []
    for Q in Qs:
        c1 = (LOv + Q - 1) // Q
        c2 = HIv // Q
        X = c2 - c1 + 1
        if X >= z * z:
            continue
        r0 = (-c1) % Q
        for c in range(max(c1, z + 1), c2 + 1):
            if not rgh[c - LOv]:
                continue
            if s[c]:
                continue          # 素数，跳过
            if s[N - Q * c]:
                cnt_comp += 1
                if len(ex) < 10:
                    ex.append((Q, c, N - Q * c))
    print(f"  B 区「c 合数且 z-粗糙 且 N-Qc 素」的实例数: {cnt_comp}")
    for e in ex:
        print(f"    Q={e[0]} c={e[1]} N-Qc={e[2]}")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
