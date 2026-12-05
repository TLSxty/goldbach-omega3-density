import numpy as np
from math import isqrt


def sieve(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    return [i for i, v in enumerate(sieve(n)) if v]


def bigfac(x, z, pm):
    out = []
    for p in pm:
        if p * p > x:
            break
        while x % p == 0:
            if p <= z:
                return None          # 有 <=z 的素因子，不是 z-粗糙
            out.append(p); x //= p
    if x > 1:
        if x <= z:
            return None
        out.append(x)
    return out


def run(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    LO, HI = N // 3 + 1, 2 * N // 3
    isp = sieve(HI + 2)
    pm = primes_upto(HI)
    rgh = np.ones(HI + 1, bool)
    for p in pm:
        if p <= z:
            rgh[p::p] = False
    mv = np.arange(LO, HI + 1)
    Cm = rgh[mv] & isp[N - mv]
    idx = np.nonzero(Cm)[0]
    nC = len(idx)

    cnt = dict(N3=0, A2=0, A1=0, N4=0, sum_dS=0, viol1=0, viol2=0)
    for i in idx:
        m = LO + i
        f = bigfac(m, z, pm)
        if f is None:
            continue
        k = len(f)
        if k >= 5:
            print("F1 violated:", m, f)
            return
        if k == 4:
            cnt["N4"] += 1; cnt["sum_dS"] += 6; continue
        if k < 3:
            continue
        q1, q2, q3 = f
        t = (2 * N / 3) / m
        d_exact = 1 + (q3 < t * q2) + (q3 < t * q1)
        d_bound = 1 + (q3 < 2 * q2) + (q3 < 2 * q1)
        if d_bound < d_exact:
            cnt["viol2"] += 1
        cnt["N3"] += 1
        cnt["A2"] += (q3 < 2 * q2)
        cnt["A1"] += (q3 < 2 * q1)
        cnt["sum_dS"] += d_bound

    n3, a2, a1 = cnt["N3"], cnt["A2"], cnt["A1"]
    ub = n3 + a2 + a1 + 6 * cnt["N4"]
    print(f"N={N} z={z} |C|={nC}")
    print(f"  N3={n3} ({n3/nC:.6f})  A2={a2} ({a2/nC:.6f})  "
          f"A1={a1} ({a1/nC:.6f})  6N4={6*cnt['N4']} ({6*cnt['N4']/nC:.6f})")
    print(f"  UB={ub} ({ub/nC:.6f})   slack={0.30 - ub/nC:+.6f}  "
          f"allowed_rel_err={(0.30 - ub/nC)/(ub/nC):.4f}")
    print(f"  sum_dS={cnt['sum_dS']} ({cnt['sum_dS']/nC:.6f})  viol_bound={cnt['viol2']}")


run(10 ** 7)
