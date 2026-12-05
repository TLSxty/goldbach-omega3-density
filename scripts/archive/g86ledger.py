"""决定性的账本表：
  T <= N3*S(D) + sum_{d<=D}|E_d| + C(D)
其中 C(D) = sum_{d>D, d|P(z), d 平方自由, (d,N)=1} A_d  （恒等式）
D=z 时 sum_{d<=z}|E_d| 是定理（引理 B'），故只需 C(z) 的解析上界。

本脚本同时给出：
  (a) C(D) 的精确值（全枚举）
  (b) 密度上界 N3 * sum_{d>D, sqfree, z-smooth, (d,N)=1} 1/d
  (c) 总界 / 0.30|C|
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


def z_of(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    return z


def sf_divisors(z, N):
    """全部 z-光滑平方自由且 (d,N)=1 的 d <= N，返回排序列表。"""
    ps = [int(p) for p in primes_upto(z) if N % int(p) != 0]
    cur = {1}
    for p in ps:
        add = {d * p for d in cur if d * p <= N}
        cur |= add
    return sorted(cur)


def run(e):
    N = 10 ** e
    z = z_of(N)
    lo = N // 3 + 1
    hi = 2 * N // 3
    LEN = hi - lo + 1
    print(f"=== N=10^{e}  z={z}  LEN={LEN} ===")

    sm = primes_upto(z)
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

    # g_m = (N-m) 的 z-光滑部分（自动 (g_m,N)=1）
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

    # S(D) = sum_{d<=D} mu(d)/phi(d)
    DL = sf_divisors(z, N)
    print(f"#sqfree z-smooth (d,N)=1 d<=N : {len(DL)}   max={DL[-1]}")

    Ds = sorted(set([z, 2 * z, int(N ** 0.25), int(N ** 0.2857), int(N ** 0.30),
                     int(N ** 0.3435), z * z, int(N ** 0.40), int(N ** 0.45),
                     isqrt(N), int(N ** 0.60)]))
    # 每个 d 的 phi
    phi = {1: 1}
    for d in DL:
        if d == 1:
            continue
        # d 的素因子
        x = d
        f = 1
        for p in [int(q) for q in sm]:
            if x % p == 0:
                f *= (p - 1)
                x //= p
                if x % p == 0:
                    f *= p  # 实际上不平方自由，防御性
        phi[d] = f

    S = {}
    dens = {}
    acc = sum(1.0 / d for d in DL)
    for D in Ds:
        s1 = 0.0
        for d in DL:
            if d <= D:
                x = d
                w = 0
                for p in [int(q) for q in sm]:
                    if x % p == 0:
                        w += 1
                s1 += ((-1) ** w) / phi[d]
        S[D] = s1
        dens[D] = acc - sum(1.0 / d for d in DL if d <= D)

    # 精确 C(D)
    Cx = {D: 0 for D in Ds}
    small = [int(p) for p in sm]
    for i in np.nonzero(ind3)[0]:
        g = int(gp[i])
        fac = []
        x = g
        for p in small:
            if p * p > x:
                break
            if x % p == 0:
                while x % p == 0:
                    x //= p
                fac.append(p)
        if x > 1:
            fac.append(x)
        ds = [1]
        for p in fac:
            ds = ds + [d * p for d in ds]
        for D in Ds:
            Cx[D] += sum(1 for d in ds if d > D)

    V1 = 1.0
    for p in sm:
        pp = int(p)
        if N % pp == 0:
            continue
        V1 *= (1.0 - 1.0 / (pp - 1))
    S_inf = 1.0
    for p in sm:
        pp = int(p)
        if N % pp == 0:
            continue
        S_inf *= (1.0 - 1.0 / (pp - 1))
    # sum over all d<=N 与 sum over all d（含 d>N）之差
    S_all = 1.0
    for p in sm:
        pp = int(p)
        if N % pp == 0:
            continue
        S_all *= (1.0 - 1.0 / (pp - 1))
    print(f"[check] V1={V1:.6f}  sum_all mu/phi={S_all:.6f}  "
          f"sum_{'{d<=N}'} mu/phi={S[max(Ds)]:.6f}")
    Csize = int(round(float(rough.sum()) * V1))
    Tgt = 0.30 * Csize
    print(f"N3={N3}  V1={V1:.6f}  N3*V1={N3*V1:.1f}  |C|~={Csize}  0.30|C|={Tgt:.1f}")
    print()
    hdr = (f"{'D':>9} {'theta':>7} {'N3*S(D)':>10} {'C_exact':>9} {'N3*dens':>10} "
           f"{'tot_exact':>10} {'ratio_ex':>9} {'tot_dens':>10} {'ratio_de':>9}")
    print(hdr)
    for D in Ds:
        main = N3 * S[D]
        a = main + Cx[D]
        b = main + N3 * dens[D]
        print(f"{D:>9} {np.log(D)/np.log(N):>7.4f} {main:>10.1f} {Cx[D]:>9} "
              f"{N3*dens[D]:>10.1f} {a:>10.1f} {a/Tgt:>9.3f} {b:>10.1f} {b/Tgt:>9.3f}")
    print()
    print("(tot_exact 未含 sum|E_d|；它在 D<=z 时是定理且极小 157/772)")


if __name__ == "__main__":
    for e in [int(a) for a in sys.argv[1:]] or [7]:
        run(e)
