# -*- coding: utf-8 -*-
"""
l2loc.py   局部因子模型的精确性检验（纯算术，不需要筛）

已知事实（l2crt.py 实测）：
    |C_N| / (#{p in [N/3,2N/3]})  =  0.263410  (N=1e8)
                                 =  0.23231   (N=1e9)

本脚本检验它是否【精确等于】下面的局部因子乘积：

    delta(N,z) := PROD_{r <= z, r ∤ N} (r-2)/(r-1)

理由：p 是素数 ⟹ p 已避开 r | p（r ≤ z < p）。还要 m = N-p 无 ≤z 素因子，
即 p ≢ N (mod r)。
   * 若 r | N：p ≡ N ≡ 0 (mod r) 已被素性排除 ⟹ 这个 r 不产生额外筛除，因子 1
   * 若 r ∤ N：p 在 mod r 的 r-1 个非零类里，排除 1 个 ⟹ 因子 (r-2)/(r-1)
   * 特例 r=2 且 2∤N：N 奇，p 奇 ⟹ p ≡ N mod 2 自动成立？不。N 偶是本题前提
     （Goldbach），故 2|N，走第一支。

这个乘积若与实测吻合，则 E_Q = (1-delta)·nP/Q 是【确定性可算的主项】，
缺口 B 里的 c_Q 完全确定，(II) 纯粹是涨落。

用法: python l2loc.py 8 9 10 11 12
"""
import sys
from math import isqrt


def sieve_bool(n):
    s = bytearray(b"\x01") * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return s


def delta(N, z):
    s = sieve_bool(int(z))
    prod = 1.0
    cnt_nN = 0
    cnt_rest = 0
    for r in range(2, int(z) + 1):
        if not s[r]:
            continue
        if N % r == 0:
            cnt_nN += 1
        else:
            prod *= (r - 2.0) / (r - 1.0)
            cnt_rest += 1
    return prod, cnt_nN, cnt_rest


def main():
    es = [int(x) for x in sys.argv[1:]] or [8, 9]
    meas = {8: 0.263410, 9: 0.232310}   # 来自 l2crt.py / l2gapb.py 实测
    print("%-8s %-6s %-14s %-14s %-10s %-8s %s"
          % ("N", "z", "delta(乘积)", "实测 nC/nP", "相对差", "r|N", "r∤N"))
    for e in es:
        N = 10 ** e
        z = int(round(N ** 0.2))
        d, a, b = delta(N, z)
        if e in meas:
            m = meas[e]
            print("%-8.0e %-6d %-14.8f %-14.8f %+.2e  %-6d %d"
                  % (N, z, d, m, d / m - 1, a, b))
        else:
            print("%-8.0e %-6d %-14.8f %-14s %-10s %-6d %d"
                  % (N, z, d, "(未测)", "-", a, b))
    print()
    print("说明：若相对差 ~1e-5，则主项 E_Q = (1-delta)·nP/Q 是【确定性的】，")
    print("      缺口 B 中的 c_Q 无自由参数，(II) 纯为涨落。")


if __name__ == "__main__":
    main()
