"""渐近分析：把 g98 的界化成只依赖 z 的 DP，对任意 N 秒算。

判据（P3 归一化后）：
    P3 * S(D) + Tail(D) <= 0.30 * V1
其中
    S(D)   = sum_{d<=D, d|P(z), sqfree, (d,N)=1} mu(d)/phi(d)
    Tail(D)= sum_{d>D, 同上} F(log(LEN/d)/log z)/phi(d)      (d<=LEN, Y>=z)
    Tail += #{d > max(D, LEN)}（每个贡献 1）
    V1     = prod_{p<=z, p∤N}(1 - 1/(p-1))
    LEN    = N/3,  z = floor(N^(1/5))
DP：按 log d 分桶，对每个素数更新 signed/unsigned 权重。
"""
import numpy as np
from math import log, exp

GAMMA = 0.5772156649015329
F = None
_U = None

def build_F(h=1e-4):
    global F, _U
    u = np.arange(0.0, 20.0 + 2 * h, h)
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
    F, _U = Fv, u
    return Fv, u

def Fval(s):
    if F is None:
        build_F()
    if s >= _U[-1]:
        return float(F[-1])
    return float(np.interp(s, _U, F))


def primes_upto(n):
    if n < 2:
        return []
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]


def analyse(N, thetas, nb=1600):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    ps = [p for p in primes_upto(z) if N % p != 0]
    LEN = N // 3
    Lz = log(z)
    Lmax = log(float(LEN)) + 1e-9
    h = Lmax / nb

    # bucket 的 log d 用 j*h 表示
    sgn = np.zeros(nb + 2)      # sum mu(d)/phi(d)
    pos = np.zeros(nb + 2)      # sum 1/phi(d)
    cnt = np.zeros(nb + 2)      # 计数（用于 d>LEN 的尾部）
    sgn[0] = 1.0; pos[0] = 1.0; cnt[0] = 1.0
    for p in ps:
        lp = log(p)
        sh = int(round(lp / h))
        if sh < 1:
            sh = 1
        w = 1.0 / (p - 1)
        sgn[sh:] += -w * sgn[:-sh].copy()
        pos[sh:] += w * pos[:-sh].copy()
        cnt[sh:] += cnt[:-sh].copy()

    V1 = 1.0
    for p in ps:
        V1 *= 1.0 - 1.0 / (p - 1)

    P3 = 0.144657013684
    budget = 0.30 * V1
    print(f"\n===== N=1e{log(float(N),10):.1f}  z={z}  #primes(use)={len(ps)}  "
          f"V1={V1:.6f}  0.30V1={budget:.6f}")
    print(f"{'theta':>6} {'D':>12} {'P3S(D)':>8} {'Tail':>8} {'和':>8} "
          f"{'预算/和':>8} 判定")
    js = np.arange(nb + 2) * h
    for th in thetas:
        D = float(N) ** th
        mask_le = js <= log(D) + 1e-12
        S = float(sgn[mask_le].sum())
        # 尾部
        tl = 0.0
        for j in range(nb - 1):
            dd = exp(js[j])
            if dd <= D or dd > LEN:
                continue
            Y = LEN / dd
            if Y < z:
                tl += 1.0 * pos[j] * dd     # 近似：该桶每个 d 贡献 1，乘 phi 权重还原
                continue
            tl += Fval(log(Y) / Lz) * pos[j]
        # d > LEN 的部分：每个贡献 1
        cnt_le = float(cnt[nb - 1])
        tot_cnt = float(cnt.sum())
        num_gt = tot_cnt - cnt_le
        if D > LEN:
            tl = 0.0
            num_gt = float(cnt.sum()) - float(cnt[mask_le].sum())
        else:
            tl += num_gt
        val = P3 * S + tl
        print(f"{th:>6.2f} {D:>12.0f} {P3*S:>8.4f} {tl:>8.4f} {val:>8.4f} "
              f"{budget/val:>8.3f} {'PASS' if val <= budget else 'FAIL'}")


if __name__ == "__main__":
    thetas = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]
    for e in [7, 8, 10, 12, 15, 20, 30, 50]:
        analyse(10 ** e, thetas)
