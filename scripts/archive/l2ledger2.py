# -*- coding: utf-8 -*-
r"""
l2ledger2.py —— 【诚实账本】每一项标注来源：定理 / 实测 / 纯代数

【三条候选路线，各自的 theta* 与"还缺什么"】

路线 R1（分带 CS，尾部 sum 用实测 A）
    sum_tail D^2 <= sum_band (max_band U) * (sum_band A) - 2*AE + E2
    缺：sum_band A 的实测值（非定理）

路线 R2（分带 CS，尾部 sum 全可证 U）
    sum_tail D^2 <= sum_band (max_band U) * (sum_band U) - 2*AE + E2
    缺：无（除 head 的 D^2）

路线 R3（L1 + 单点 max）
    sum_tail D^2 <= (max_tail U) * (sum_tail |D|)
    缺：sum_tail |D| 的界 = L1 型定理（BFI/BV 可给，但量级差 3000 倍，见下）

【关于 R3 的量级检查（重要）】
经典 BV/BFI 的绝对值和界形如  (xQ)^{1/2}(log x)^5 + x(log x)^{-A}。
取 Q = x^{1/2}：第一项 = x^{3/4}。对 x=1e8 即 1e6，而 |C_N| = 495835。
本问题需要的 sum|D| 界约 313（= Allowed/maxU = 1.045e6/3333）。
故 BFI 给出的量级比需要的松约 3000 倍。R3 实际不可用。

本脚本输出 R1/R2 的 theta*，以及各量在 theta=0.625 处的数值。

用法：python l2ledger2.py 7 8 9 [nb]
"""
import sys
import numpy as np
from l2theta3 import build, band_bound


def band_bound_u(Qtmp, Utmp, nb):
    """sum_band(max U) * sum_band(U)：全可证"""
    if len(Qtmp) == 0:
        return 0.0
    lo, hi = np.log10(Qtmp.min()), np.log10(Qtmp.max())
    if hi - lo < 1e-9:
        return float(Utmp.max() * Utmp.sum())
    edges = np.linspace(lo, hi, nb + 1)
    tot = 0.0
    for k in range(nb):
        m = (np.log10(Qtmp) >= edges[k]) & (np.log10(Qtmp) < edges[k + 1])
        if m.any():
            tot += float(Utmp[m].max() * Utmp[m].sum())
    return tot


def solve(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed = d["nC"], d["Qs"], d["A"], d["E"], d["D"], d["U"], d["Allowed"]
    out = {}
    for tag in ("R1", "R2"):
        best = None
        for th in np.arange(0.500, 0.676, 0.0025):
            head = Qs <= N ** th
            h = float((D[head] ** 2).sum())
            if tag == "R1":
                t = band_bound(Qs[~head], U[~head], A[~head], nb)
            else:
                t = band_bound_u(Qs[~head], U[~head], nb)
            aet = float((A[~head] * E[~head]).sum()); e2t = float((E[~head] ** 2).sum())
            tot = h + t - 2 * aet + e2t
            if tot <= Allowed:
                best = th
                break
        out[tag] = best
    # R3 的量级
    tail = Qs > N ** 0.5
    sD = float(np.abs(D[tail]).sum())
    maxU = float(U[tail].max())
    for tag, best in out.items():
        print("  %-4s theta* = %s" % (tag, ("%.4f" % best) if best else ">0.675"))
    print("  R3 : sum_tail|D|(实测)=%.1f  max_tail U=%.1f  -> 实测 sumD2 界/|C|=%.4f"
          % (sD, maxU, maxU * sD / nC))
    print("       BFI 型界 x^{3/4}/|C| = %.1f 倍实测  -> R3 需定理强度差 %.0f 倍"
          % (N ** 0.75 / nC, N ** 0.75 / max(sD, 1)))
    return out


def main(Ns, nb=32):
    print("\n########## 诚实账本（R1/R2 的 theta*） ##########")
    rows = []
    for N in Ns:
        d = build(N, 1.0)
        print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| ====="
              % (N, d["nC"], len(d["Qs"]), d["Allowed"] / d["nC"]))
        print("  sumA/|C|=%.6f  sumE/|C|=%.6f  sumU/|C|=%.4f  sumA2/|C|=%.4f"
              % (d["A"].sum() / d["nC"], d["E"].sum() / d["nC"],
                 d["U"].sum() / d["nC"], (d["A"] ** 2).sum() / d["nC"]))
        o = solve(N, nb)
        rows.append((N, o["R1"], o["R2"]))
    print("\n########## 汇总 ##########")
    print("%-10s %-12s %-12s" % ("N", "R1 theta*", "R2 theta*"))
    for N, r1, r2 in rows:
        print("%-10d %-12s %-12s"
              % (N, ("%.4f" % r1) if r1 else ">0.675",
                 ("%.4f" % r2) if r2 else ">0.675"))
    print("文献：BV 0.500 | BFI 0.5714 | Maynard 0.600 | Pascadi 0.6168 | LP 0.625")


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = 32
    if len(args) > 1 and args[-1].isdigit() and len(args[-1]) <= 3:
        nb = int(args[-1]); args = args[:-1]
    main([10 ** int(e) for e in (args or ["8"])], nb)
