"""用**可证的**密度界重算账本：
   A_d <= #{m in I_z : d | N-m} = |I_z| * rho(d)/d = |I_z| / phi(d)
   => sum_{d>D} A_d <= |I_z| * S2(D),  S2(D) = sum_{d>D, d|P(z), sqfree, (d,N)=1} 1/phi(d)
判据： N3*S(D) + |I_z|*S2(D) + sum_{d<=D}|E_d|  <=  0.30|C|
"""
import numpy as np
from math import isqrt

SIZES = {
    7: dict(z=25, Iz=545289, N3=60510, C=158418),
    8: dict(z=39, Iz=4957370, N3=618183, C=1305242),
}


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def run(e):
    N = 10 ** e
    z = SIZES[e]['z']
    Iz = SIZES[e]['Iz']
    N3 = SIZES[e]['N3']
    Cs = SIZES[e]['C']
    ps = [int(p) for p in primes_upto(z) if N % int(p) != 0]
    items = [(1, 1, 0)]      # (d, phi, omega)
    for p in ps:
        items += [(dd * p, ph * (p - 1), w + 1) for dd, ph, w in items]
    items = [(dd, ph, w) for dd, ph, w in items if dd <= N]
    items.sort()
    V1 = 1.0
    for p in ps:
        V1 *= (1.0 - 1.0 / (p - 1))
    tot1 = sum(1.0 / ph for _, ph, _ in items)
    Ds = [z, 2 * z, int(N ** 0.25), int(N ** 0.2857), int(N ** 0.30),
          int(N ** 0.3435), int(N ** 0.35), z * z, int(N ** 0.40),
          int(N ** 0.45), isqrt(N), int(N ** 0.60)]
    Tgt = 0.30 * Cs
    print(f"=== N=10^{e}  z={z}  |I_z|={Iz}  N3={N3}  |C|={Cs}  "
          f"0.30|C|={Tgt:.1f}  V1={V1:.6f}  #d={len(items)} ===")
    print(f"    N3*V1={N3*V1:.1f}   sum_all 1/phi={tot1:.6f}")
    print(f"{'D':>9} {'theta':>7} {'S(D)':>9} {'N3*S(D)':>10} {'S2(D)':>9} "
          f"{'Iz*S2':>10} {'BOUND':>10} {'/0.30|C|':>9}")
    for D in Ds:
        s1 = sum(((-1) ** w) / ph for dd, ph, w in items if dd <= D)
        s2 = tot1 - sum(1.0 / ph for dd, ph, w in items if dd <= D)
        main = N3 * s1
        tail = Iz * s2
        b = main + tail
        print(f"{D:>9} {np.log(D)/np.log(N):>7.4f} {s1:>9.6f} {main:>10.1f} "
              f"{s2:>9.6f} {tail:>10.1f} {b:>10.1f} {b/Tgt:>9.3f}")
    print()


if __name__ == "__main__":
    for e in (7, 8):
        run(e)
