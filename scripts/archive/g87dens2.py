"""尾部 C(D) 的可证密度上界：对比 1/d 与 1/phi(d) 两种密度。"""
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


def z_of(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    return z


def run(e):
    N = 10 ** e
    z = z_of(N)
    ps = [int(p) for p in primes_upto(z) if N % int(p) != 0]
    # 枚举 z-光滑平方自由 d（(d,N)=1），按 d 排序
    items = [(1, 1)]  # (d, phi)
    for p in ps:
        new = [(dd * p, ph * (p - 1)) for dd, ph in items]
        items += new
    # 只保留 d <= N（d > 2N/3 时 A_d = 0，因 N-m < d）
    items = [(dd, ph) for dd, ph in items if dd <= N]
    items.sort()
    print(f"=== N=10^{e}  z={z}  #d={len(items)}  max d={items[-1][0]} ===")
    Ds = [z, 2 * z, int(N ** 0.25), int(N ** 0.2857), int(N ** 0.30), int(N ** 0.3435),
          z * z, int(N ** 0.40), int(N ** 0.45), isqrt(N), int(N ** 0.60)]
    tot_d = sum(1.0 / dd for dd, _ in items)
    tot_ph = sum(1.0 / ph for _, ph in items)
    print(f"sum 1/d = {tot_d:.6f}   sum 1/phi(d) = {tot_ph:.6f}")
    print(f"{'D':>10} {'theta':>7} {'S1=sum_{d>D}1/d':>17} {'S2=sum_{d>D}1/phi':>19}")
    for D in Ds:
        s1 = tot_d - sum(1.0 / dd for dd, _ in items if dd <= D)
        s2 = tot_ph - sum(1.0 / ph for dd, ph in items if dd <= D)
        print(f"{D:>10} {np.log(D)/np.log(N):>7.4f} {s1:>17.6f} {s2:>19.6f}")


if __name__ == "__main__":
    for e in [int(a) for a in sys.argv[1:]] or [7]:
        run(e)
