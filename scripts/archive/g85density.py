"""对比尾部的"密度预测"与真值。

C(D) = sum_{d>D, d|P(z), d 平方自由} A_d          （恒等式，见 g84tailexact.py）
密度预测：A_d ~ N3/d   （Omega_z=3 与 m≡N mod d 近似独立）
       => C(D) ~ N3 * sum_{d>D, d|P(z), sqfree} 1/d

若预测与真值接近，则尾部只需一个"一阶矩/平均"型引理，而非常强的逐模数分布定理。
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


def sf_divisor_table(z):
    """返回 z-光滑平方自由数的 1/d 累加（按 d 排序）。用去重集合。"""
    ps = [int(p) for p in primes_upto(z)]
    cur = {1}
    for p in ps:
        cur |= {d * p for d in list(cur)}
    return sorted(cur)


def run(e):
    N = 10 ** e
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    ds = sf_divisor_table(z)          # 全部 z-光滑平方自由数，最大 = prod_{p<=z} p >>> N
    ds = [d for d in ds if d <= N]
    print(f"=== N=10^{e}  z={z}  #{{sqfree z-smooth d <= N}} = {len(ds)} ===")

    Ds = [z, 2 * z, int(N ** 0.25), int(N ** 0.2857), int(N ** 0.30), int(N ** 0.3435),
          z * z, int(N ** 0.40), int(N ** 0.45), isqrt(N), int(N ** 0.60)]
    print(f"{'D':>10} {'theta':>7} {'sum_{d<=D}1/d':>14} {'sum_{d>D}1/d':>14}")
    for D in Ds:
        s1 = sum(1.0 / d for d in ds if d <= D)
        s2 = sum(1.0 / d for d in ds if d > D)
        print(f"{D:>10} {np.log(D)/np.log(N):>7.4f} {s1:>14.6f} {s2:>14.6f}")

    s_tot = sum(1.0 / d for d in ds)
    print(f"\nsum over ALL sqfree z-smooth d<=N of 1/d = {s_tot:.6f}")
    print("(对比 prod_{p<=z}(1+1/p) 会更大，因为含 d>N 的项)")


if __name__ == "__main__":
    for e in [int(a) for a in sys.argv[1:]] or [7]:
        run(e)
