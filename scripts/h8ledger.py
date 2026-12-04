"""
h8ledger.py — FT 卷积原理（Lemma 4.10）覆盖 theta=1/2 后，逐项核算账本。

目标（平台原题）：T_N := #{m in C_N : Omega(N-m)=3} <= 0.30 * |C_N|，
C_N = {m in [N/3, 2N/3] : P^-(m) > z 且 P^-(N-m) > z}，z = floor(N^{1/5})。

对合 m <-> N-m 给出 T_N = #{W in I_z : Omega_z(W)=3, P^-(N-W) > z}。

Möbius 恒等式（精确，m in I_z 时 p|N 的 p<=z 自动不整除 N-m）：
    T_N = sum_{d|P(z), (d,N)=1} mu(d) A_d
        = N3*V1 + Err,     Err = sum_d mu(d) E_d,  E_d = A_d - N3/phi(d)
        = N3*V1 - N3*S2(D) + Err_{<=D} + Tail_{>D}
V1 = prod_{p<=z, p ndiv N} (1 - 1/(p-1))，|C_N| ≈ |I_z| * V1。
判据：T_N <= 0.30 |C_N|  <=>  (N3 V1 + |Err|) / (|I_z| V1) <= 0.30  （近似）
"""
import numpy as np, math, sys
from math import isqrt


def primes_upto(n):
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    s = np.ones(n + 1, dtype=bool); s[0] = s[1] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def sieve_rough(nlo, nhi, z):
    """返回 bool 数组，下标 i 对应 n = nlo + i，True 表示 P^-(n) > z"""
    seg = np.ones(nhi - nlo + 1, dtype=bool)
    for p in primes_upto(z):
        st = ((nlo + p - 1) // p) * p
        if st <= nhi:
            seg[st - nlo::p] = False
    return seg


def sieve_prime(nlo, nhi):
    seg = np.ones(nhi - nlo + 1, dtype=bool)
    for p in primes_upto(isqrt(nhi) + 1):
        st = max(p * p, ((nlo + p - 1) // p) * p)
        if st <= nhi:
            seg[st - nlo::p] = False
    for q in primes_upto(isqrt(nhi) + 1):
        if nlo <= q <= nhi:
            seg[q - nlo] = True
    return seg


def omega_z_array(lo, hi, z):
    n = hi - lo + 1
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    om = np.zeros(n, dtype=np.int16)
    for p in primes_upto(isqrt(hi)):
        if p <= z:
            continue
        hit = np.nonzero(rem % p == 0)[0]
        while hit.size:
            rem[hit] //= p
            om[hit] += 1
            hit = hit[rem[hit] % p == 0]
    om += (rem > 1)
    return om


def gen_sqfree_divisors(Plist, N, limit):
    out = []; n = len(Plist)
    sys.setrecursionlimit(200000)

    def rec(i, d, phi, mu):
        if i == n:
            out.append((d, phi, mu)); return
        rec(i + 1, d, phi, mu)
        p = Plist[i]
        if N % p != 0 and d * p <= limit:
            rec(i + 1, d * p, phi * (p - 1), -mu)

    rec(0, 1, 1, 1)
    out.sort()
    return out


def run(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N: z += 1
    while z ** 5 > N: z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    LEN = hi - lo + 1
    pr = [int(p) for p in primes_upto(z)]
    om = omega_z_array(lo, hi, z)
    Iz = sieve_rough(lo, hi, z)
    nIz = int(Iz.sum()); N3 = int((Iz & (om == 3)).sum())

    Vm = 1.0
    for p in pr: Vm *= 1.0 - 1.0 / p
    V1 = 1.0
    for p in pr:
        if N % p: V1 *= 1.0 - 1.0 / (p - 1)

    # N-m 侧：粗糙（<=z 素因子）与素数
    nlo, nhi = N - hi, N - lo
    rgh = sieve_rough(nlo, nhi, z)[::-1]      # 下标 i <-> m = lo+i
    isp = sieve_prime(nlo, nhi)[::-1]
    Cn = Iz & rgh
    nC = int(Cn.sum())
    T = int((Iz & (om == 3) & rgh).sum())

    print(f"\n===== N=10^{round(math.log10(N))}  z={z}  LEN={LEN} =====")
    print(f"|I_z|={nIz}  N3={N3}  N3/|I_z|={N3/nIz:.6f}   V1={V1:.6f}  |I_z|V1={nIz*V1:.1f}")
    print(f"|C_N|(双侧粗糙)={nC}   T_N={T}   T/|C_N|={T/nC:.6f}   0.30|C_N|={0.30*nC:.1f}")
    print(f"N3*V1={N3*V1:.1f}   预算 0.30|C_N|-N3V1={0.30*nC-N3*V1:.1f}")

    ds = gen_sqfree_divisors(pr, N, hi)
    Dv = np.array([d for d, _, _ in ds], dtype=np.int64)
    PHI = np.array([p for _, p, _ in ds], dtype=np.float64)
    MU = np.array([m for _, _, m in ds], dtype=np.float64)
    print(f"#sqfree z-smooth (d,N)=1 divisors <=2N/3 : {len(ds)}  dmax={Dv[-1]}")

    mv = lo + np.nonzero(Iz & (om == 3))[0]
    A = np.array([int(np.count_nonzero(mv % d == (N % d))) for d, _, _ in ds], dtype=np.int64)
    E = A.astype(np.float64) - N3 / PHI
    chk = int(round(float(MU @ A)))
    print(f"[校验] sum mu(d)A_d = {chk}   T_N = {T}   {'OK' if chk == T else 'MISMATCH'}")

    budget = 0.30 * nC
    print(f"{'theta':>7} {'D':>12} {'#d':>5} {'S(D)':>9} {'N3*S2':>9} "
          f"{'Err':>9} {'Tail':>9} {'合计':>10} {'/|C_N|':>8} {'判':>5}")
    for th in [0.20, 0.25, 1/3, 0.3435, 0.40, 0.45, 0.50, 0.55, 0.60, 1.0]:
        Dth = N ** th
        lo_m = Dv <= Dth
        S = float(MU[lo_m] @ (1.0 / PHI[lo_m]))
        S2 = float(MU[~lo_m] @ (1.0 / PHI[~lo_m]))
        Err = float(MU[lo_m] @ E[lo_m])
        Tail = float(MU[~lo_m] @ A[~lo_m].astype(np.float64))
        tot = N3 * V1 - N3 * S2 + Err + Tail
        ok = 'PASS' if tot <= budget else 'FAIL'
        print(f"{th:>7.4f} {Dth:>12.0f} {int(lo_m.sum()):>5} {S:>9.6f} {N3*S2:>9.1f} "
              f"{Err:>9.1f} {Tail:>9.1f} {tot:>10.1f} {tot/nC:>8.6f} {ok:>5}")


if __name__ == "__main__":
    for e in ([int(a) for a in sys.argv[1:]] or [7]):
        run(10 ** e)
