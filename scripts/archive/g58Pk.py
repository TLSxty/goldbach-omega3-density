"""大样本：P_k 分布（k=1..4）与 T/|C|，检验是否收敛到解析 P3=0.144657。

抽样 m 均匀取自 (N/3, 2N/3]；对 z-rough 的 m 做完全分解得 Omega(m)。
"""
import sys, math, random
import numpy as np

random.seed(20261204)
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].tolist()


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    while True:
        c = random.randrange(1, n)
        x = y = random.randrange(0, n)
        d, cnt = 1, 0
        while d == 1:
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            d = math.gcd(abs(x - y), n)
            cnt += 1
            if cnt > 4000000:
                break
        if 1 < d < n:
            return d


def omega(n):
    if n <= 1:
        return 0
    cnt, stack = 0, [n]
    while stack:
        m = stack.pop()
        while True:
            if m == 1:
                break
            if is_prime(m):
                cnt += 1
                break
            d = pollard(m)
            stack.append(d)
            m //= d
    return cnt


def run(N, nsamp, batch=4000):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    pr = np.array(primes_upto(z), dtype=np.int64)
    lo, hi = N // 3 + 1, 2 * N // 3
    span = hi - lo + 1
    hist = np.zeros(6, dtype=np.int64)   # hist[k] over z-rough
    histC = np.zeros(6, dtype=np.int64)  # over both-rough
    nI = nC = 0
    done = 0
    while done < nsamp:
        b = min(batch, nsamp - done)
        ms = np.array([lo + random.randrange(span) for _ in range(b)],
                      dtype=np.int64)
        rm = ~((ms[:, None] % pr[None, :]) == 0).any(axis=1)
        nm = N - ms
        rn = ~((nm[:, None] % pr[None, :]) == 0).any(axis=1)
        for i in np.nonzero(rm)[0]:
            k = omega(int(ms[i]))
            if k > 5:
                k = 5
            hist[k] += 1
            nI += 1
            if rn[i]:
                histC[k] += 1
                nC += 1
        done += b
    print('=== N=1e%.1f  z=%d  samp=%d  z-rough=%d  both=%d'
          % (math.log10(N), z, nsamp, nI, nC))
    tot = hist[1:5].sum()
    tC = histC[1:5].sum()
    print('  k     P_k(I_z)      P_k(C)      J_k(box)    J_k/sum')
    JKs = [1.0, 1.3862943611, 0.4060916335, 0.0148863467]
    SJ = 2.8072723413
    for k in (1, 2, 3, 4):
        print('  %d   %.6f      %.6f    %.7f   %.6f'
              % (k, hist[k] / tot, histC[k] / tC if tC else 0,
                 JKs[k - 1], JKs[k - 1] / SJ))
    print('  T/|C| = %.6f   N3/|I_z| = %.6f   差 %+.6f'
          % (histC[3] / tC if tC else 0, hist[3] / tot,
             (histC[3] / tC - hist[3] / tot) if tC else 0))
    sys.stdout.flush()


if __name__ == '__main__':
    ns = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    for e in [int(a) for a in sys.argv[1].split(',')]:
        run(10 ** e, ns)
