# weak7.py —— Term I 的平凡上界：mcnt_Q <= |C|，故 Term I <= |C| * Sum 1/phi(Q)
#
# 这是关键简化：mcnt_Q = #{m in C : m >= Qb} <= |C|（子集计数），
# 所以  Sum_Q mcnt_Q/phi(Q) <= |C| * Sum_Q 1/phi(Q)  —— 完全不需要任何筛法。
#
# 本脚本算 S0 = Sum_Q 1/phi(Q)，并与真值 S1、门槛 0.30 对照。
#
# 用法: python weak7.py <N>

import numpy as np
import sys
from math import isqrt, log


def prime_list(limit):
    s = np.ones(limit + 1, dtype=bool)
    s[:2] = False
    i = 2
    while i * i <= limit:
        if s[i]:
            s[i * i::i] = False
        i += 1
    return np.nonzero(s)[0]


def run(N):
    z = int(round(N ** 0.2))
    sp = prime_list(int((2 * N / 3) ** (1.0 / 3)) + 5)
    A = sp[sp > z]
    BMAX = int((2 * N / (3.0 * (z + 1))) ** 0.5) + 5
    Bp = prime_list(BMAX)
    Bp = Bp[Bp > z]

    S0 = 0.0
    n = 0
    for a in A:
        a = int(a)
        for b in Bp:
            b = int(b)
            if b < a:
                continue
            if a * b * b >= (2 * N) // 3:
                continue
            S0 += 1.0 / ((a - 1) * (b - 1))
            n += 1

    print("N=1e%-2d z=%d  pairs=%d" % (int(round(log(N, 10))), z, n))
    print("  S0 = Sum_Q 1/phi(Q)                = %.6f" % S0)
    print("  Term I 平凡上界 = |C|*S0 /|C|      = %.6f" % S0)
    print("  P-BR 允许 eta                      = %.6f" % (0.30 - S0))
    print("")


def main():
    for e in (sys.argv[1:] or ["7", "8", "9"]):
        run(10 ** int(e))


if __name__ == "__main__":
    main()
