"""v3 组合账本：三尺度复核（1e7 / 1e8 全枚举 + 1e9 抽样）。

对应文档 12-可检验命题-单文件自包含.md 的 §六.1 与 §六.5。
用法:  python l2final12.py 7 8          # 全枚举
       python l2final12.py 9 600000     # 抽样（第二参数 = 抽样点数）
       python l2final12.py 8 --z 30     # 指定 z（鲁棒性检查）
"""
import sys
import numpy as np
from math import isqrt

EULER = 0.5772156649015329
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def sieve_bool(n):
    s = np.ones(n + 1, bool)
    s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = False
    return s


def primes_upto(n):
    return [i for i, v in enumerate(sieve_bool(n)) if v]


def zroot(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    return z


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def bigfac(x, z, pm):
    """x 的 >z 素因子（按重数）。若 x 有 <=z 的素因子则返回 None。

    注意：<=z 的素数只能用来「判否」，不能进 out。
    """
    out = []
    for p in pm:
        if p * p > x:
            break
        while x % p == 0:
            if p <= z:
                return None          # 有 <=z 的素因子，x 不是 z-粗糙
            out.append(p)
            x //= p
    if x > 1:
        if x <= z:
            return None
        out.append(x)
    return out


def tally(m, z, pm, N, cnt):
    f = bigfac(m, z, pm)
    if f is None:
        return
    k = len(f)
    if k >= 5:
        cnt["viol_F1"] += 1
        return
    if k == 4:
        cnt["N4"] += 1
        cnt["sum_dS"] += 6
        return
    if k < 3:
        return
    q1, q2, q3 = f
    t = (2 * N / 3) / m
    d_exact = 1 + (q3 < t * q2) + (q3 < t * q1)
    d_bound = 1 + (q3 < 2 * q2) + (q3 < 2 * q1)
    if d_bound < d_exact:
        cnt["viol_bound"] += 1
    cnt["N3"] += 1
    cnt["A2"] += (q3 < 2 * q2)
    cnt["A1"] += (q3 < 2 * q1)
    cnt["sum_dS"] += d_bound


def run(N, nsamp=None, zfix=None):
    z = zfix if zfix is not None else zroot(N)
    LO, HI = N // 3 + 1, 2 * N // 3
    pm = primes_upto(isqrt(HI) + 1)          # 只到 sqrt(HI)，够做 bigfac
    cnt = dict(N3=0, A1=0, A2=0, N4=0, sum_dS=0, viol_F1=0, viol_bound=0, nC=0)

    if nsamp is None:
        isp = sieve_bool(HI + 2)
        rgh = np.ones(HI + 1, bool)
        for p in primes_upto(z):
            rgh[p::p] = False
        mv = np.arange(LO, HI + 1)
        Cm = rgh[mv] & isp[N - mv]          # 布尔掩码
        idx = np.nonzero(Cm)[0]
        cnt["nC"] = len(idx)
        for i in idx:
            tally(LO + i, z, pm, N, cnt)
        nC = cnt["nC"]
        err = 0.0
    else:
        rng = np.random.default_rng(20261203)
        for _ in range(nsamp):
            m = int(rng.integers(LO, HI + 1))
            if bigfac(m, z, pm) is None:     # 有 <=z 的素因子
                continue
            if not is_prime(N - m):
                continue
            cnt["nC"] += 1
            tally(m, z, pm, N, cnt)
        nC = max(cnt["nC"], 1)
        err = 1.0 / nC ** 0.5

    n3, a1, a2, n4 = cnt["N3"], cnt["A1"], cnt["A2"], cnt["N4"]
    ub = n3 + a2 + a1 + 6 * n4
    ub_r = ub / nC
    print(f"N={N}  z={z}  |C|={nC}" + ("  (抽样)" if nsamp else "  (全枚举)"))
    print(f"  N3={n3} ({n3/nC:.6f})  A2={a2} ({a2/nC:.6f})  "
          f"A1={a1} ({a1/nC:.6f})  6N4={6*n4} ({6*n4/nC:.6f})")
    print(f"  UB/|C|={ub_r:.6f}" + (f" ± {err*ub_r:.6f}" if nsamp else "")
          + f"   余量={0.30-ub_r:+.6f}  允许相对误差={(0.30-ub_r)/ub_r:.4f}")
    print(f"  sum_dS/|C|={cnt['sum_dS']/nC:.6f}  viol_F1={cnt['viol_F1']}  "
          f"viol_bound={cnt['viol_bound']}")
    print(f"  剥离 6N4 后: {(n3+a2+a1)/nC:.6f}")
    return ub_r


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    exps = []
    nsamp = None
    zfix = None
    args = sys.argv[1:]
    i = 0
    while i < len(args):
        a = args[i]
        if a == "--z":
            zfix = int(args[i + 1])
            i += 2
            continue
        if len(a) <= 2 and a.isdigit():
            exps.append(int(a))
        else:
            nsamp = int(a)
        i += 1
    for e in exps:
        run(10 ** e, nsamp=nsamp, zfix=zfix)
