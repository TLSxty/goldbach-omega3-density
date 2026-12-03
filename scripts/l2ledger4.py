"""
l2ledger4.py —— 用抽样在更大的 N 上确认四项组合账本

账本（已由 l2final8.py 在两尺度上逐点验证）：
    Sigma_Q A_Q  <=  N3 + A2 + A1 + 6*N4
其中（全部在 C_N = {m in [N/3,2N/3] : m z-rough, N-m 素数} 上计数）
    N3 = #{Omega_z = 3}
    A2 = #{Omega_z = 3 且 q3 < 2 q2}
    A1 = #{Omega_z = 3 且 q3 < 2 q1}
    N4 = #{Omega_z >= 4}      （Omega_z >= 5 不可能，见下）

支柱（可手证）：z = floor(N^{1/5})，且对 N >= 1e6 有 z^5 > 2N/3 > m，
故 m 不能含 5 个 >z 的素因子，Omega_z(m) <= 4。

本脚本不再逐点枚举整个区间（1e9 上太慢），改为在 [N/3, 2N/3] 上
均匀抽样，用 Miller-Rabin 判定 N-m 素性，对 z-粗糙样本分解 m。
输出各量与 nC 的比及其抽样误差。

用法：python l2ledger4.py 9 [样本数，默认 1200000]
"""
import sys
from math import isqrt
import numpy as np

sys.path.insert(0, r"D:\goldbach")
from l2theta3 import primes_upto  # noqa: E402

# ---- Miller-Rabin (确定性，n < 3.3e24) ----
_B = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for p in _B:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _B:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def zroot(N):
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    return z


def run(N, nsamp):
    z = zroot(N)
    LO, HI = N // 3 + 1, 2 * N // 3
    span = HI - LO + 1
    assert z ** 5 > 2 * N // 3, "支柱1 失效：z^5 <= 2N/3"

    small = primes_upto(z)
    fac_p = primes_upto(isqrt(HI) + 2)

    rng = np.random.default_rng(20261203)
    ms = rng.integers(LO, HI + 1, size=nsamp, dtype=np.int64)

    n_rough = 0
    n_CN = 0
    cnt = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    sds = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    A2 = A1 = 0

    for m in ms.tolist():
        ok = True
        for p in small:
            if m % p == 0:
                ok = False
                break
        if not ok:
            continue
        n_rough += 1
        if not is_prime(N - m):
            continue
        n_CN += 1
        # 分解 m（m 是 z-粗糙，全部素因子 > z）
        x = m
        f = []
        for p in fac_p:
            if p * p > x:
                break
            while x % p == 0:
                f.append(p)
                x //= p
        if x > 1:
            f.append(x)
        f.sort()
        r = len(f)
        cnt[r] = cnt.get(r, 0) + 1
        if r >= 5:
            continue
        ds = 0
        for a in range(r):
            for b in range(a + 1, r):
                if f[a] * f[b] * f[b] < 2 * N // 3:
                    ds += 1
        sds[r] += ds
        if r == 3:
            q1, q2, q3 = f
            if q3 < 2 * q2:
                A2 += 1
            if q3 < 2 * q1:
                A1 += 1

    if n_CN == 0:
        print("样本不足")
        return

    print(f"\n{'='*72}")
    print(f"N={N:.0e}  z={z}  z^5={z**5:.4e}  2N/3={2*N//3:.4e}"
          f"  （支柱1 通过）")
    print(f"样本 {nsamp}   z-粗糙 {n_rough}   C_N {n_CN}")
    print(f"密度估计 nC/nR = {n_CN/n_rough:.6f}")

    def est(c):
        p = c / n_CN
        se = (p * (1 - p) / n_CN) ** 0.5
        return p, se

    print(f"\n  {'量':<14}{'占比 (C_N)':>14}{'±1σ':>12}")
    for k in range(1, 6):
        if cnt[k]:
            p, se = est(cnt[k])
            print(f"  Omega={k:<8}{p:>14.6f}{se:>12.6f}")
    print(f"  Omega>=5 的个数 = {cnt[5]}  （必须为 0）")

    pN3, sN3 = est(cnt[3])
    pA2, sA2 = est(A2)
    pA1, sA1 = est(A1)
    pN4, sN4 = est(cnt[4])
    ub = pN3 + pA2 + pA1 + 6 * pN4
    seb = (sN3**2 + sA2**2 + sA1**2 + 36 * sN4**2) ** 0.5
    print(f"\n  账本 UB/nC = {ub:.6f} ± {seb:.6f}"
          f"      门槛 0.30   余量 {0.30-ub:+.6f}"
          f"（{(0.30-ub)/0.30*100:.1f}%）")
    print(f"    分项：N3={pN3:.6f}  A2={pA2:.6f}  A1={pA1:.6f}"
          f"  6N4={6*pN4:.6f}")
    print(f"  实测 SigmaA/nC（抽样）= "
          f"{sum(k*v for k, v in sds.items())/n_CN:.6f}")
    print(f"  允许的相对误差 = {(0.30/ub - 1)*100:.1f}%")


if __name__ == "__main__":
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    ns = int(sys.argv[2]) if len(sys.argv) > 2 else 1200000
    run(10 ** e, ns)
