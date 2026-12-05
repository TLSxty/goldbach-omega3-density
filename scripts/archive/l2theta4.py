# -*- coding: utf-8 -*-
r"""
l2theta4.py —— 【全可证版】把 sum_band A 也换成可证量，看 theta* 变成多少

【动机】
l2theta3.py 的分带链是

    sum_tail D^2 <= sum_band (max_band U) * (sum_band A)  - 2*AE_tail + E2_tail

其中 max 用了可证的单点上界 U，但 sum_band A 用的是**实测** A。
严格说 sum_band A 也需要控制。本脚本对比三种"sum 的来源"：

  SUM=0  实测 sum_band A                      （l2theta3 的口径，非全可证）
  SUM=1  可证 sum_band U                      （最保守，U 是 A 的单点上界）
  SUM=2  混合：min(实测 A, U) = A 本身（等价 SUM=0），仅用于自检

并输出每种口径下的 theta*。若 SUM=1 的 theta* 仍 <= 0.575，则整条链在 BFI 水平内闭合。

用法：python l2theta4.py 7 8 [nb]
"""
import sys
import numpy as np
from l2theta3 import build


def band_bound2(Qtmp, Utmp, Atmp, nb, mode):
    if len(Qtmp) == 0:
        return 0.0
    lo, hi = np.log10(Qtmp.min()), np.log10(Qtmp.max())
    if hi - lo < 1e-9:
        return Utmp.max() * (Atmp.sum() if mode == 0 else Utmp.sum())
    edges = np.linspace(lo, hi, nb + 1)
    tot = 0.0
    for k in range(nb):
        m = (np.log10(Qtmp) >= edges[k]) & (np.log10(Qtmp) < edges[k + 1])
        if m.any():
            s = Atmp[m].sum() if mode == 0 else float(Utmp[m].sum())
            tot += Utmp[m].max() * s
    return tot


def run(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed = d["nC"], d["Qs"], d["A"], d["E"], d["D"], d["U"], d["Allowed"]
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| nb=%d ====="
          % (N, nC, len(Qs), Allowed / nC, nb))
    print("sumA/|C|=%.6f  sumU/|C|=%.4f  sumA2/|C|=%.4f  违反U<A=%d"
          % (A.sum() / nC, U.sum() / nC, (A * A).sum() / nC, int((U < A).sum())))
    for mode, name in ((0, "sum=实测A"), (1, "sum=可证U")):
        best = None
        print("  --- %s ---" % name)
        print("  %-8s %-7s %-12s %-12s %-10s %-8s"
              % ("theta", "#tail", "BAND/|C|", "合计/|C|", "比值", "判定"))
        for th in np.arange(0.525, 0.676, 0.025):
            head = Qs <= N ** th
            h = float((D[head] ** 2).sum())
            t = band_bound2(Qs[~head], U[~head], A[~head], nb, mode)
            aet = float((A[~head] * E[~head]).sum()); e2t = float((E[~head] ** 2).sum())
            tot = h + t - 2 * aet + e2t
            ok = tot <= Allowed
            if ok and best is None:
                best = th
            print("  %-8.3f %-7d %-12.4f %-12.4f %-10.4f %-8s"
                  % (th, int((~head).sum()), t / nC, tot / nC, tot / Allowed,
                     "PASS" if ok else "FAIL"))
        print("  >>> theta* (%s) = %s" % (name, ("%.4f" % best) if best else ">0.675"))
    print("  >>> 文献：BFI 0.5714 / Maynard 0.600 / LP 0.625")
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
