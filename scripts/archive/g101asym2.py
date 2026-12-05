"""渐近判定 v2 —— 归一化写清楚，扫 N=1e7..1e30。

全部相对 N3 归一化。要证：  T / N3  <=  0.30 * V1 / P3
  T = sum_{d|P(z), sqfree, (d,N)=1} mu(d) A_d
    = N3 * S(D)  +  sum_{d<=D} mu(d) E_d  +  sum_{d>D} mu(d) A_d
  其中 S(D) = sum_{d<=D} mu(d)/phi(d)

两个上界（都无条件）：
  (a) 基本引理  A_d <= |I_z| F(s_d)/phi(d) (1+o(1)),  s_d = log(LEN/d)/log z,  需 s_d>=1
  (b) 平凡      A_d <= LEN/d + 1

于是  Tail/N3 <= sum_{d>D} min( F(s_d)/(P3 phi(d)),  LEN/(d N3) + 1/N3 )
      = sum_j min( F(s_j)/P3 * pos_j,  cnt_j*(LEN/(d_j N3) + 1/N3) )
用 LEN/N3 = 1/(P3 Vm)（因 N3 = P3*|I_z| 且 |I_z| = LEN*Vm）。
"""
import numpy as np
from math import log, exp

GAMMA = 0.5772156649015329
_F = {}

def build_F(h=2e-4):
    if h in _F:
        return _F[h]
    u = np.arange(0.0, 16.0 + 2 * h, h)
    Fv = np.zeros_like(u)
    g = 2.0 * GAMMA
    m3 = int(np.searchsorted(u, 3.0))
    Fv[:m3] = g / np.maximum(u[:m3], 0.5)
    lag = int(round(1.0 / h))
    for i in range(m3 + 1, len(u)):
        G = Fv[i - 1] * u[i - 1]
        if i - 1 - lag >= 0 and i - 2 - lag >= 0:
            G += 0.5 * h * (Fv[i - 1 - lag] + Fv[i - 2 - lag])
        Fv[i] = G / u[i]
    _F[h] = (u, Fv)
    return u, Fv

def Fval(s):
    u, Fv = build_F()
    if s >= u[-1]:
        return float(Fv[-1])
    return float(np.interp(s, u, Fv))


def primes_upto(n):
    if n < 2:
        return []
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]


P3 = 0.144657013684


def analyse(N, thetas, nb=500):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    ps = [p for p in primes_upto(z) if N % p != 0]
    LEN = N // 3
    Lz = log(float(z))
    Lmax = log(float(LEN)) + 1e-9
    h = Lmax / nb

    sgn = np.zeros(nb + 2)
    pos = np.zeros(nb + 2)
    cnt = np.zeros(nb + 2)
    sgn[0] = 1.0; pos[0] = 1.0; cnt[0] = 1.0
    for p in ps:
        sh = max(1, int(round(log(float(p)) / h)))
        if sh > nb:
            continue
        w = 1.0 / (p - 1)
        sgn[sh:] += -w * sgn[:-sh]
        pos[sh:] += w * pos[:-sh]
        cnt[sh:] += cnt[:-sh]

    V1 = 1.0
    for p in ps:
        V1 *= 1.0 - 1.0 / (p - 1)
    Vm = 1.0
    for p in [q for q in primes_upto(z)]:
        Vm *= 1.0 - 1.0 / p

    budget = 0.30 * V1 / P3
    js = np.arange(nb + 2) * h
    dd = np.exp(js)

    print(f"\n===== N=1e{log(float(N),10):.1f}  z={z}  pi(z)={len(ps)}+  "
          f"V1={V1:.6f}  Vm={Vm:.6f}")
    print(f"  预算 0.30 V1/P3 = {budget:.5f}")
    print(f"{'theta':>6} {'S(D)':>8} {'P3S':>7} {'Tail/N3':>8} {'和':>8} "
          f"{'预算/和':>8} 判定")

    for th in thetas:
        D = float(N) ** th
        le = js <= log(D) + 1e-12
        S = float(sgn[le].sum())
        tl = 0.0
        for j in range(nb + 2):
            if le[j]:
                continue
            dj = dd[j]
            cj = float(cnt[j])
            if cj <= 0.0:
                continue
            b = cj * (1.0 / (P3 * Vm * dj) + 1.0 / (P3 * LEN * Vm))
            if dj > LEN:
                tl += b
                continue
            Y = LEN / dj
            sd = log(Y) / Lz
            a = Fval(sd) / P3 * float(pos[j]) if sd >= 1.0 else b
            tl += min(a, b)
        val = P3 * S + tl
        print(f"{th:>6.2f} {S:>8.4f} {P3*S:>7.4f} {tl:>8.4f} {val:>8.4f} "
              f"{budget/val:>8.3f} {'PASS' if val <= budget else 'FAIL'}")


if __name__ == "__main__":
    thetas = [0.20, 0.30, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70]
    for e in [7, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30]:
        analyse(10 ** e, thetas)
