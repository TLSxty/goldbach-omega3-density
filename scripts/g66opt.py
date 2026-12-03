"""短区间区域的精确代价 + 最优 theta。

对 m = q1*q2*q3（升序），令 u_i = log q_i / log N，u1<=u2<=u3，u1+u2+u3 = 1（近似）。
固定 (q1,q2) 后 q3 的 AP 区间长度 L = X/(q1q2)，模数 d = N^theta。
L >= d  <=>  u1+u2 <= 1 - theta。

**可证事实（严格）**：u1<=u2<=u3、Σu=1  ==>  u1+u2 <= 2/3。
   证：u2 >= (u1+u2)/2，故 u3 >= u2 >= (u1+u2)/2，
       1 = u1+u2+u3 >= (u1+u2) + (u1+u2)/2 = 1.5(u1+u2)  ==>  u1+u2 <= 2/3。
所以 theta <= 1/3 时短区间区域**空**。

theta > 1/3 时，区域 = {(u1,u2): u1<=u2, u1+u2 > 1-theta, u3=1-u1-u2 >= u2 >= u1 >= 0.2}。

代价：
   长区间部分：线性筛 -> 每个三元组的密度贡献 <= V(z)F(s)，s = 5*theta
   短区间部分：完全无法处理，只能用 N3（= 密度 1）兜底
所以
   T <= frac*N3 + (1-frac)*N3*V(z)*F(5theta)      [严格]
   T/|C| <= P3*[ frac/V(z) + (1-frac)*F(5theta) ]
注意 frac/V(z) 这一项，V(z)≈0.29 时放大约 3.4 倍——这是把短区间整块丢掉的真代价。
"""
import sys
import numpy as np
from math import isqrt, log

EULER = 0.5772156649015329
TWO_EG = 2 * np.exp(EULER)
ZG_GUESS = 0.144657013684
TARGET = 0.30


def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = False
    return np.nonzero(s)[0].astype(np.int64)


def F_of(s):
    """线性筛上界函数 F(s)：s<=3 时 = 2e^g/s。s>3 需数值积分，这里只用到 s<=2.5。"""
    if s <= 3.0:
        return TWO_EG / s
    raise ValueError('s>3 需要递推')


def study(N, fine=False):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    L = log(N)
    pr = primes_upto(isqrt(hi))

    LEN = hi - lo + 1
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    om = np.zeros(LEN, np.int8)
    rough = np.ones(LEN, bool)
    for p in pr:
        p = int(p)
        if p * p > hi:
            break
        idx = np.arange((-lo) % p, LEN, p, dtype=np.int64)
        if idx.size == 0:
            continue
        idx = idx[(rem[idx] % p) == 0]
        if idx.size == 0:
            continue
        if p <= z:
            rough[idx] = False
        while idx.size:
            rem[idx] //= p
            om[idx] += 1
            idx = idx[(rem[idx] % p) == 0]
    om += (rem > 1)
    Iz = int(rough.sum())
    m3 = np.nonzero(rough & (om == 3))[0] + lo
    N3 = int(m3.size)
    del rem, om, rough

    V1 = 1.0
    for p in pr:
        p = int(p)
        if p > z:
            break
        if N % p:
            V1 *= 1 - 1.0 / (p - 1)
    P3 = N3 / Iz
    C = Iz * V1

    q12 = np.zeros(N3, dtype=np.int64)
    for i, mm in enumerate(m3):
        x = int(mm)
        fs = []
        for p in pr:
            p = int(p)
            if p * p > x:
                break
            while x % p == 0:
                fs.append(p)
                x //= p
            if len(fs) >= 3:
                break
        if x > 1:
            fs.append(x)
        if len(fs) < 3:
            fs = fs + [1] * (3 - len(fs))
        q12[i] = fs[0] * fs[1]

    u12 = np.log(q12.astype(np.float64)) / L
    print('N=%.0e z=%d |I_z|=%d N3=%d V1=%.6f P3=%.6f' % (N, z, Iz, N3, V1, P3))
    print('  u12 = log(q1q2)/logN : min %.4f  max %.4f   上界 2/3 = %.4f  %s'
          % (u12.min(), u12.max(), 2.0 / 3.0,
             'OK' if u12.max() <= 2.0 / 3.0 + 1e-3 else '*** 违反 2/3 ***'))
    print()
    print('  theta   frac(u12>1-theta)   F(5t)   bound/|C|  P3*[...]   余量   判定')
    print('  ' + '-' * 84)
    thetas = ([1.0 / 3 + 0.001 * k for k in range(0, 26, 2)] if fine else
              [0.25, 0.30, 1.0 / 3, 0.34, 0.35, 0.36, 0.375, 0.39, 0.40, 0.42,
               0.45, 0.475, 0.50])
    for th in thetas:
        frac = float(np.count_nonzero(u12 > 1.0 - th)) / N3
        F = F_of(5 * th) if 5 * th <= 3 else float('nan')
        b = P3 * (frac / V1 + (1 - frac) * F)
        print('  %.4f   %.6f            %.5f   %.6f   %.6f  %.4f  %s'
              % (th, frac, F, b, b, TARGET / b, 'PASS' if b < TARGET else 'FAIL'))
    sys.stdout.flush()


if __name__ == '__main__':
    args = sys.argv[1:] or ['7']
    fine = 'fine' in args
    for a in args:
        if a == 'fine':
            continue
        study(10 ** int(a), fine)
