"""渐近判定 v3 —— 归一化修正版。

要证：  T/N3 <= 0.30 * V1/P3
分拆：  T = N3*S(D) + sum_{d<=D} mu(d)E_d + sum_{d>D} mu(d)A_d
故只需
        sum_{d>D} A_d / N3  <=  0.30*V1/P3 - S(D) + (可忽略的 E 项)

对每个平方自由 z-光滑 d 的上界（均无条件）：
  A_d <= min( |I_z| * F(s_d)/phi(d),  LEN/d + 1 ),   s_d = log(LEN/d)/log z
注意 |I_z| = LEN*Vm,  N3 = P3*LEN*Vm,  故 |I_z|/N3 = 1/P3, LEN/N3 = 1/(P3*Vm)。
"""
import numpy as np
from math import log, exp

GAMMA = 0.5772156649015329
_FC = {}

def build_F(h=2e-4):
    if h in _FC:
        return _FC[h]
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
    _FC[h] = (u, Fv)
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
V1_FIX = None

def analyse(N, thetas, nb=700):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    allp = primes_upto(z)
    ps = [p for p in allp if N % p != 0]
    LEN = N // 3
    Lz = log(float(z))
    Lmax = log(float(LEN)) + 1e-9
    h = Lmax / nb

    sgn = np.zeros(nb + 2); pos = np.zeros(nb + 2); cnt = np.zeros(nb + 2)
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
    for p in allp:
        Vm *= 1.0 - 1.0 / p

    budget = 0.30 * V1 / P3
    js = np.arange(nb + 2) * h
    dd = np.exp(js)

    print(f"\n===== N=1e{log(float(N),10):.2f}  z={z}  V1={V1:.5f} Vm={Vm:.5f}  "
          f"预算 0.30V1/P3={budget:.5f}")
    print(f"{'theta':>6} {'S(D)':>8} {'budget-S':>9} {'Tail/N3':>9} {'判定':>5} "
          f"{'余量':>6}")
    for th in thetas:
        D = float(N) ** th
        le = js <= log(D) + 1e-12
        S = float(sgn[le].sum())
        tl = 0.0
        for j in range(nb + 2):
            if le[j]:
                continue
            cj = float(cnt[j])
            if cj <= 0.0:
                continue
            dj = dd[j]
            # 平凡：AP 里的元素个数 + 1，再换成 /N3
            b = (LEN / dj + 1.0) / (P3 * LEN * Vm)
            if dj <= LEN:
                sd = log(LEN / dj) / Lz
                a = Fval(sd) / (P3 * float(pos[j])) if sd >= 1.0 else np.inf
                tl += min(a, b)
            else:
                tl += b
        val = S + tl          # 这是 T/N3 的上界
        print(f"{th:>6.2f} {S:>8.4f} {budget-S:>9.4f} {tl:>9.4f} "
              f"{'PASS' if val <= budget else 'FAIL':>5} {budget/val:>6.3f}")


if __name__ == "__main__":
    thetas = [0.20, 0.25, 0.30, 0.40, 0.50, 0.60]
    for e in [7, 8, 9, 10, 12, 14, 16, 18, 20]:
        analyse(10 ** e, thetas)
