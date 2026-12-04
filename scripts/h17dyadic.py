"""
h17dyadic.py -- 显式核算二进分块的块数与误差预算.

Lemma 4.10 (FT) 要求 alpha 支撑在 m ~ M、beta 支撑在 n ~ N1 (二进区间).
本脚本枚举所有可能贡献的 (M, N1) 块, 统计块数, 并算出误差预算与主项的比值.

用法: python h17dyadic.py [e ...]
"""
import sys, math

EG = 0.5772156649015329
TWOV = 2.0 * math.exp(EG)


def blocks(N, verbose=False):
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    L = math.log(N)

    # m 的范围: z^2 < m < 2N/(3z)   [m = q1 q2 > z^2; m = W/n < (2N/3)/z]
    mlo = z * z
    mhi = 2.0 * N / (3.0 * z)
    # 二进 M: [M, 2M) 与 (mlo, mhi) 相交
    Ms = []
    M = 1
    while M <= mhi:
        if 2 * M > mlo and M <= mhi:
            Ms.append(M)
        M *= 2

    total = 0
    rows = []
    for M in Ms:
        # m in [M, 2M) 与 mn in (N/3, 2N/3] => n in (N/(6M), 2N/(3M)]
        nlo = N / (6.0 * M)
        nhi = 2.0 * N / (3.0 * M)
        nlo = max(nlo, z)                      # n > z
        # n 的二进块
        N1 = 1
        cnt = 0
        pairs = []
        while N1 <= nhi:
            if 2 * N1 > nlo and N1 <= nhi:
                cnt += 1
                pairs.append(N1)
            N1 *= 2
        total += cnt
        Xmin = M * (pairs[0] if pairs else 0)
        Xmax = 2 * M * (2 * pairs[-1] if pairs else 0)
        rows.append((M, cnt, pairs, Xmin, Xmax))

    if verbose:
        print(f"  N={N:.0e} z={z} L={L:.3f}")
        print(f"  m in ({mlo:.0f}, {mhi:.1f}),  M 块数 = {len(Ms)}")
        for M, cnt, pairs, Xmin, Xmax in rows:
            print(f"    M={M:<12d} n-blocks={cnt:<2d} N1={pairs}  "
                  f"X=MN1 in [{Xmin:.3g}, {Xmax:.3g}]")
    return dict(N=N, z=z, L=L, nblk=total, nM=len(Ms),
                est=0.4 * L / math.log(2), rows=rows)


if __name__ == "__main__":
    es = [int(a) for a in sys.argv[1:]] or [7]
    for e in es:
        N = 10 ** e
        r = blocks(N, verbose=(e <= 8))
        print(f"\n  === N=1e{e}: M 块 {r['nM']}, 总二进块 {r['nblk']}, "
              f"理论 0.4L/ln2 = {r['est']:.1f}")
        # 误差预算: 每块 <= N/(log N)^A (用 MN1 <= 2N/3)
        # 线性筛主项 X V1 = 3*N3*V1 ~ 3*P3*|Iz|*V1 ~ 3*P3*(N/L)*(c/L)
        # 直接用比值: 总误差 / 主项 = nblk * N/L^A / (N/L^2) = nblk * L^2 / L^A
        for A in (4, 6, 8, 10):
            ratio = r['nblk'] * r['L'] ** 2 / r['L'] ** A
            print(f"      A={A:<2d}: 总误差/主项 ~ {ratio:.3e}"
                  f"{'  OK (o(1))' if ratio < 1e-3 else ''}")
        print()
