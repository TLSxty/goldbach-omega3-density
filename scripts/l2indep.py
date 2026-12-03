"""
l2indep.py —— 检验「乘性条件与 N-m 的素性无关」这一关键假设

背景：由 l2tri2.py 已验证的可证上界
    d_S(m) <= 1 + [q3 < 2 q2] + [q3 < 2 q1]        (m 的 >z 素因子 q1<=q2<=q3)
故
    SigmaA <= N3 + A2 + A1 + 6*N4
其中 N3 = #{m in C_N : Omega_z=3}，A2 = #{m in C_N : Omega_z=3, q3<2q2}，
      A1 = #{... q3<2q1}，N4 = #{m in C_N : Omega_z>=4}。

难点：C_N 含「N-m 是素数」这一条，于是每个 N3/A2/A1 都是筛法计数（parity 障碍）。
关键问题：**这三个量与 nC 的比，是否等于「同样的乘性条件在 z-粗糙数中的比」？**
若相等，则只需证纯乘性计数（无素数、无 AP），再乘 |C_N| 即可。

本脚本对每个乘性条件 C 计算两个比：
    R_C   = #{m in I, m z-rough, C(m)} / #{m in I, m z-rough}
    R'_C  = #{m in C_N, C(m)} / |C_N|
若 R'_C ≈ R_C，则独立性成立。

用法：python l2indep.py 7 8
"""
import sys
from math import isqrt
import numpy as np

sys.path.insert(0, r"D:\goldbach")
from l2theta3 import primes_upto  # noqa: E402


def build(N):
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    LO, HI = N // 3 + 1, 2 * N // 3
    s = np.ones(HI + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(HI) + 1):
        if s[p]:
            s[p * p::p] = False
    mv = np.arange(LO, HI + 1)
    rgh = np.ones(mv.size, bool)
    for p in primes_upto(z):
        rgh[mv % p == 0] = False
    prime_ok = s[N - mv]
    Cm = rgh & prime_ok
    return dict(N=N, z=z, mv=mv, rgh=rgh, Cm=Cm,
                nR=int(rgh.sum()), nC=int(Cm.sum()))


def bigfac(x, z, pm):
    out = []
    for p in pm:
        if p <= z:
            continue
        if p * p > x:
            break
        while x % p == 0:
            out.append(p)
            x //= p
    if x > 1:
        out.append(x)
    return out


def run(N):
    d = build(N)
    z, mv, rgh, Cm = d["z"], d["mv"], d["rgh"], d["Cm"]
    nR, nC = d["nR"], d["nC"]
    pm = primes_upto(int((2 * N / 3) ** 0.5) + 2)

    # 分子：分别在「全部 z-粗糙」与「C_N」上计数
    stat = {k: [0, 0] for k in
            ("O3", "O3_A2", "O3_A1", "O4plus", "O5plus")}

    idx = np.nonzero(rgh)[0]
    for i in idx.tolist():
        m = int(mv[i])
        f = bigfac(m, z, pm)
        r = len(f)
        if r < 3:
            continue
        f.sort()
        q1, q2, q3 = f[0], f[1], f[2]
        inC = 1 if Cm[i] else 0
        stat["O3"][0] += 1
        stat["O3"][1] += inC
        if q3 < 2 * q2:
            stat["O3_A2"][0] += 1
            stat["O3_A2"][1] += inC
        if q3 < 2 * q1:
            stat["O3_A1"][0] += 1
            stat["O3_A1"][1] += inC
        if r >= 4:
            stat["O4plus"][0] += 1
            stat["O4plus"][1] += inC
        if r >= 5:
            stat["O5plus"][0] += 1
            stat["O5plus"][1] += inC

    print(f"\n=== N={N:.0e} z={z} nR={nR} nC={nC} "
          f"density={nC/nR:.6f} ===")
    print(f"{'条件':<10}{'#(z-rough)':>12}{'R_C':>10}"
          f"{'#(C_N)':>10}{'R_Cp':>10}{'R_Cp/R_C':>10}")
    for k in ("O3", "O3_A2", "O3_A1", "O4plus", "O5plus"):
        a, b = stat[k]
        R = a / nR
        Rp = b / nC if nC else 0.0
        print(f"{k:<10}{a:>12d}{R:>10.5f}{b:>10d}{Rp:>10.5f}"
              f"{(Rp/R if R else 0):>10.4f}")

    # 组合上界两种算法
    A = stat["O3_A2"][1]
    Bq = stat["O3_A1"][1]
    N3 = stat["O3"][1]
    N4 = stat["O4plus"][1]
    tot = N3 + A + Bq + 6 * N4
    print(f"\n  组合上界 N3+A2+A1+6*N4 = {tot}  = {tot/nC:.6f} nC"
          f"   (门槛 0.30)")
    print(f"    其中 N3={N3} A2={A} A1={Bq} 6*N4={6*N4}")
    print(f"  若把每个量替换为 R_C*nC：", end="")
    tot2 = (stat["O3"][0] + stat["O3_A2"][0] + stat["O3_A1"][0]
            + 6 * stat["O4plus"][0]) / nR * nC
    print(f"{tot2:.1f} = {tot2/nC:.6f} nC")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
