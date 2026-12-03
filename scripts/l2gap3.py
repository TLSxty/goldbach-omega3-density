# -*- coding: utf-8 -*-
r"""
l2gap3.py —— R1 与 R2 之间那 0.065 个 theta 的差距，能不能补上？

【背景】
R1（尾部 sum_band 用实测 A）：theta* = 0.5425 / 0.555 / 0.55
R2（尾部 sum_band 用可证 U）：theta* = 0.6075 / 0.625 / ?
差距全部来自 sum_band A 换成了 sum_band U，而 U/A ≈ 4（1e8：0.6124/0.1576）。

【核心想法：A 的 sum 不需要上界，需要的是"带权平均"的上界】
注意分带链里真正需要的是 sum_band A，而 A 本身满足一个**初等恒等式**：

    sum_{Q in band} A_Q = sum_{m in C} d_band(m),   d_band(m) = #{Q in band : Q | m}

d_band(m) <= d(m)（m 的因子个数），而 m ∈ [N/3, 2N/3]。于是

    sum_{Q in band} A_Q <= sum_{m in C} d(m)

这仍然不是闭式。但另一个方向：A_Q <= min(U_Q, X_Q)，且 A_Q 是整数计数。
本脚本测三条更紧的 sum 上界：

  S1 = sum_band U                      （R2，最松）
  S2 = sum_band min(U_Q, c*E_Q)        （c 待定，用 U 与 E 的关系）
  S3 = sum_band A                      （R1，实测）
  S4 = sum_band (A 的"可证代理"=1+pi(c2)-pi(c1-1) 当 X<z^2 时；其余用 U）

S4 是关键：X<z^2 时 A 的上界是**精确计数**（c 只能取 1 或素数），
不是 Selberg 的 X/G。而 max_band U 仍然用 U（那是另一个因子）。

用法：python l2gap3.py 7 8 [nb]
"""
import sys
import numpy as np
from l2theta3 import build


def band_terms(Qtmp, Utmp, Atmp, Stmp, nb):
    """返回 sum_band(max U * sum S)"""
    if len(Qtmp) == 0:
        return 0.0
    lo, hi = np.log10(Qtmp.min()), np.log10(Qtmp.max())
    if hi - lo < 1e-9:
        return float(Utmp.max() * Stmp.sum())
    edges = np.linspace(lo, hi, nb + 1)
    tot = 0.0
    for k in range(nb):
        m = (np.log10(Qtmp) >= edges[k]) & (np.log10(Qtmp) < edges[k + 1])
        if m.any():
            tot += float(Utmp[m].max() * Stmp[m].sum())
    return tot


def run(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed, z = (d["nC"], d["Qs"], d["A"], d["E"],
                                      d["D"], d["U"], d["Allowed"], d["z"])
    # S4：X<z^2 时用精确的 1+pi(c2)-pi(c1-1)，其余用 U
    # 注意：build 里 U 的 base 已经是这个精确值（见 l2theta3.build），
    # 故 S4 == U 在 X<z^2 段；真正能省的是"max U"用更紧的量。
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| z=%d zi2=%d ====="
          % (N, nC, len(Qs), Allowed / nC, z, z * z))
    print("sumA/|C|=%.6f sumU/|C|=%.4f  U/A=%.3f  maxU=%.1f  maxA=%.1f"
          % (A.sum() / nC, U.sum() / nC, U.sum() / A.sum(), U.max(), A.max()))

    # 逐 Q 的 U/A 分布
    r = U / np.maximum(A, 1.0)
    print("U/A 分位：50%%=%.2f 90%%=%.2f 99%%=%.2f max=%.2f"
          % (np.percentile(r, 50), np.percentile(r, 90),
             np.percentile(r, 99), r.max()))

    variants = [
        ("S1 sum=U       ", U),
        ("S3 sum=A(实测) ", A),
        ("S2 sum=min(U,4A)", np.minimum(U, 4.0 * A)),
        ("S5 sum=(A+U)/2 ", 0.5 * (A + U)),
    ]
    for name, S in variants:
        best = None
        row = []
        for th in np.arange(0.500, 0.676, 0.0025):
            head = Qs <= N ** th
            h = float((D[head] ** 2).sum())
            t = band_terms(Qs[~head], U[~head], A[~head], S[~head], nb)
            aet = float((A[~head] * E[~head]).sum()); e2t = float((E[~head] ** 2).sum())
            tot = h + t - 2 * aet + e2t
            if tot <= Allowed:
                best = th
                break
        print("  %s -> theta* = %s" % (name, ("%.4f" % best) if best else ">0.675"))
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
