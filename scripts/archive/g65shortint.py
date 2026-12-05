"""验证 GAP_shape.md §4.1 的区域划分是否成立。

对每个 m = q1*q2*q3 (q1<=q2<=q3, 全 > z)，q1q2 决定「固定 q1,q2 后 q3 的 AP 区间长度」
    L = X/(q1 q2)   (X = 2N/3)
若 L < d 即 q1q2 > X/d，特征和界失效，需换成「固定 q1、让 q2q3 走 AP」。
用 u 坐标：u1+u2 > 1 - theta (theta = log d/log N) 为「短区间」区。

本脚本输出：
  1) log(q1q2)/log(N) 的分布（分位数、按 theta 的累积质量）
  2) 若把「短区间」部分整块丢掉（用平凡界 N3 代替），总界变成多少
"""
import sys
import numpy as np
from math import isqrt, log

EULER = 0.5772156649015329
ZG = 0.144657013684      # P3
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


def factor_three(m, z, pr):
    """把 m 分解成排序后的素因子列表；m 是 z-粗糙的，最多 4 个因子。"""
    fs = []
    x = m
    for p in pr:
        p = int(p)
        if p * p > x:
            break
        while x % p == 0:
            fs.append(p)
            x //= p
    if x > 1:
        fs.append(x)
    return fs


def study(N):
    z = int(round(N ** 0.2))
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo, hi = N // 3 + 1, 2 * N // 3
    X = 2.0 * N / 3.0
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

    # 每个 m 的 q1q2（最小两个素因子之积）
    q12 = np.zeros(N3, dtype=np.int64)
    for i, mm in enumerate(m3):
        fs = factor_three(int(mm), z, pr)
        if len(fs) < 3:
            # Omega_z=3 但可能有重复因子，len 应恒为 3
            fs = fs + [1] * (3 - len(fs))
        q12[i] = fs[0] * fs[1]

    u12 = np.log(q12.astype(np.float64)) / L
    print('N=%.0e z=%d |I_z|=%d N3=%d' % (N, z, Iz, N3))
    print('  u12=log(q1q2)/logN 的分位数:  ', end='')
    for q in (0.05, 0.25, 0.50, 0.75, 0.95, 0.99):
        print('%.3f ' % np.quantile(u12, q), end='')
    print()
    print('  u12 范围: [%.4f, %.4f]  上界应 = 1 - u3 <= 0.8' % (u12.min(), u12.max()))
    print()
    print('  theta   d=N^theta   短区间质量 frac(u12 > 1-theta)   丢掉后的界')
    print('  ' + '-' * 78)
    for th in (0.20, 0.25, 1.0 / 3, 0.3435, 0.375, 0.40, 0.4444, 0.45, 0.50, 0.55):
        frac = float(np.count_nonzero(u12 > 1.0 - th)) / N3
        # 主项 N3*V1（此处用 N3 归一），短区间丢块用 N3 装
        # 界 = P3 * [F(5*theta) 部分的主项 + frac 部分用 1]
        print('  %.4f   1e%.2f        %.5f' % (th, th * log(N) / np.log(10), frac),
              end='')
        # F(5*theta) = 2e^gamma/(5theta) 当 5theta<=3
        s = 5 * th
        if s <= 3:
            F = 2 * np.exp(EULER) / s
        else:
            F = None
        if F is None:
            print('                          (s>3)')
        else:
            # 粗略：整块当短区间处理，界 = P3*frac*1 + P3*(1-frac)*F
            b = ZG * (frac * 1.0 + (1 - frac) * F)
            print('       %.6f  余量 %.4f  %s'
                  % (b, TARGET / b, 'PASS' if b < TARGET else 'FAIL'))
    sys.stdout.flush()


if __name__ == '__main__':
    for e in (int(a) for a in sys.argv[1:] or ['7']):
        study(10 ** e)
