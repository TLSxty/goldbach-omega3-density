# selberg_norm.py —— 小规模精确版：Selberg 最优权重的 l1 范数
# 只跑 z 小、D 小的情形，向量化 Gram 矩阵
import numpy as np
from math import log, gcd

def primes_upto(n):
    s = [True] * (n + 1); s[0] = s[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            for j in range(i * i, n + 1, i): s[j] = False
    return [i for i in range(2, n + 1) if s[i]]

def rho_of(n, rho):
    r = 1.0
    for p, v in rho.items():
        if n % p == 0:
            r *= v
    return r

def run(z, D):
    pl = primes_upto(z)
    rho = {p: (1.0 if p == 2 else 2.0) for p in pl}
    ds = [1]
    for p in pl:
        ds += [d * p for d in ds if d * p < D]
    ds.sort()
    n = len(ds)
    idx = {d: i for i, d in enumerate(ds)}
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            l = ds[i] // gcd(ds[i], ds[j]) * ds[j]
            v = rho_of(l, rho) / l
            M[i, j] = v; M[j, i] = v
    rest = list(range(1, n))
    A = M[np.ix_(rest, rest)]
    b = M[np.ix_(rest, [0])].ravel()
    lam = np.zeros(n); lam[0] = 1.0
    lam[rest] = np.linalg.solve(A, -b)
    Q = float(lam @ M @ lam)
    G = 0.0
    for d in ds:
        g = 1.0
        for p in pl:
            if d % p == 0: g *= rho[p] / (p - rho[p])
        G += g
    Pi = 1.0
    for p in pl:
        Pi *= (1.0 - rho[p] / p)
    l1 = float(np.abs(lam).sum())
    print("z=%3d D=%7d #d=%5d  Q_min=%12.6f  1/G=%12.6f  G*Pi=%.4f" % (z, D, n, Q, 1.0 / G, G * Pi))
    print("      Sum|lam|=%10.3f  max|lam|=%.3f  Sum lam^2=%10.3f   errbound=2*(Sum|lam|)^2=%12.1f" % (l1, np.abs(lam).max(), (lam ** 2).sum(), 2 * l1 * l1))
    return l1

for (z, D) in [(40, 100), (40, 200), (40, 400), (40, 800), (40, 1600), (40, 3200),
               (100, 400), (100, 1600), (100, 6400), (200, 1600), (200, 6400), (200, 25600)]:
    try:
        run(z, D)
    except Exception as e:
        print("z=%d D=%d FAIL %r" % (z, D, e))
    print()
