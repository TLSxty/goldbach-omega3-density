"""渐近判定：把 g98 的界化成只依赖 z 的 DP，扫 N=1e7..1e30。

判据（全部除以 N3 归一化）：
    P3 * S(D) + Tail(D)  <=  0.30 * V1
其中
    S(D)    = sum_{d<=D, d|P(z), sqfree, (d,N)=1} mu(d)/phi(d)
    Tail(D) = sum_{d>D}  min( F(s_d)/(P3*phi(d)),  LEN/(d*N3) + 1/N3 )
              s_d = log(LEN/d)/log z,  且 s_d>=1 时才用 F
    V1      = prod_{p<=z, p∤N}(1 - 1/(p-1))
    LEN     = N/3,  z = floor(N^(1/5))
"""
import numpy as np
from math import log, exp

GAMMA = 0.5772156649015329
_FCACHE = {}

def build_F(h=2e-4):
    key = h
    if key in _FCACHE:
        return _FCACHE[key]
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
    _FCACHE[key] = (u, Fv)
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

def analyse(N, thetas, nb=400):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    ps = [p for p in primes_upto(z) if N % p != 0]
    LEN = N // 3
    Lz = log(z + 0.0)
    Lmax = log(float(LEN)) + 1e-9
    h = Lmax / nb

    sgn = np.zeros(nb + 2)
    pos = np.zeros(nb + 2)
    cnt = np.zeros(nb + 2)
    sgn[0] = 1.0; pos[0] = 1.0; cnt[0] = 1.0
    for p in ps:
        sh = max(1, int(round(log(p) / h)))
        if sh > nb:
            continue
        w = 1.0 / (p - 1)
        sgn[sh:] += -w * sgn[:-sh]
        pos[sh:] += w * pos[:-sh]
        cnt[sh:] += cnt[:-sh]

    V1 = 1.0
    for p in ps:
        V1 *= 1.0 - 1.0 / (p - 1)
    N3 = P3 * LEN * 0.0 + 1.0     # 归一化用：所有量都已除以 N3
    budget = 0.30 * V1

    js = np.arange(nb + 2) * h
    dd = np.exp(np.minimum(js, 700))
    print(f"\n===== N=1e{log(float(N),10):.1f}  z={z}  pi(z)={len(ps)}  "
          f"V1={V1:.6f}  0.30V1={budget:.6f}")
    print(f"{'theta':>6} {'P3S(D)':>8} {'Tail':>9} {'和':>8} {'预算/和':>8} 判定")
    out = []
    for th in thetas:
        D = float(N) ** th
        D = min(D, 1e300)
        le = js <= log(D) + 1e-12
        S = float(sgn[le].sum())
        tl = 0.0
        # 尾部：逐桶
        for j in range(nb + 1):
            if le[j]:
                continue
            d = dd[j]
            if d > LEN:
                tl += float(cnt[j]) / (LEN * 0.0 + 1.0) / (P3 * LEN * 0.0 + 1.0) * 0.0
                tl += float(cnt[j])            # 每个贡献 1/N3 = 1（N3 归一化后删掉）
                continue
            Y = LEN / d
            sd = log(Y) / Lz
            a = Fval(sd) / (P3 * float(pos[j]))
            b = (Y + 1.0)
            tl += float(cnt[j]) * min(a, b)
        val = P3 * S + tl
        out.append((th, val))
        print(f"{th:>6.2f} {P3*S:>8.4f} {tl:>9.4f} {val:>8.4f} "
              f"{budget/val:>8.3f} {'PASS' if val <= budget else 'FAIL'}")
    return out


if __name__ == "__main__":
    thetas = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    for e in [7, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30]:
        analyse(10 ** e, thetas)
