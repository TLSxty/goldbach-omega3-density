"""
h9err.py — 误差项的两个口径：sum|E_d| 与 |sum mu(d)E_d|。
FT Lemma 4.10 给的是 sum_d |E_d| << X/(logX)^A；账本实际用的是 |sum mu E_d|。
两者之比即 Möbius 相消增益。
"""
import numpy as np, math, sys
from math import isqrt
import h8ledger as H


def run(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N: z += 1
    while z ** 5 > N: z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    pr = [int(p) for p in H.primes_upto(z)]
    om = H.omega_z_array(lo, hi, z)
    Iz = H.sieve_rough(lo, hi, z)
    nIz = int(Iz.sum()); N3 = int((Iz & (om == 3)).sum())
    nlo, nhi = N - hi, N - lo
    rgh = H.sieve_rough(nlo, nhi, z)[::-1]
    nC = int((Iz & rgh).sum())
    T = int((Iz & (om == 3) & rgh).sum())

    ds = H.gen_sqfree_divisors(pr, N, hi)
    Dv = np.array([d for d, _, _ in ds], dtype=np.int64)
    PHI = np.array([p for _, p, _ in ds], dtype=np.float64)
    MU = np.array([m for _, _, m in ds], dtype=np.float64)
    mv = lo + np.nonzero(Iz & (om == 3))[0]
    A = np.array([int(np.count_nonzero(mv % d == (N % d))) for d, _, _ in ds], dtype=np.int64)
    E = A.astype(np.float64) - N3 / PHI

    print(f"\n===== N=10^{round(math.log10(N))}  z={z}  N3={N3}  |C_N|={nC}  T={T} =====")
    print(f"{'theta':>7} {'D':>10} {'#d':>5} {'sum|E|':>9} {'|sum muE|':>10} "
          f"{'增益':>7} {'sum|E|/N3':>10} {'|muE|/N3':>9}")
    for th in [0.20, 0.25, 1/3, 0.3435, 0.40, 0.45, 0.50, 0.60, 1.0]:
        Dth = N ** th
        m = Dv <= Dth
        s_abs = float(np.abs(E[m]).sum())
        s_mu = abs(float(MU[m] @ E[m]))
        gain = s_abs / s_mu if s_mu > 0 else float('inf')
        print(f"{th:>7.4f} {Dth:>10.0f} {int(m.sum()):>5} {s_abs:>9.1f} {s_mu:>10.1f} "
              f"{gain:>7.2f} {s_abs/N3:>10.6f} {s_mu/N3:>9.6f}")
    print(f"[全范围] sum|E|={np.abs(E).sum():.1f}  |sum muE|={abs(float(MU @ E)):.1f}  "
          f"增益={np.abs(E).sum()/max(abs(float(MU @ E)),1e-9):.2f}")
    print(f"[主项] N3*V1={N3*sum(1.0/p for p in [0]) if False else 0:.0f}")
    V1 = 1.0
    for p in pr:
        if N % p: V1 *= 1.0 - 1.0 / (p - 1)
    print(f"N3*V1={N3*V1:.1f}  0.30|C_N|={0.30*nC:.1f}  "
          f"主项/预算={N3*V1/(0.30*nC):.4f}  余量={0.30*nC/(N3*V1):.4f}")


if __name__ == "__main__":
    for e in ([int(a) for a in sys.argv[1:]] or [7]):
        run(10 ** e)
