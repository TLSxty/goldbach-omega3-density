# -*- coding: utf-8 -*-
r"""
l2need.py —— 尾部真正需要的是什么：显式主项 + 一个"带符号修正"的上界

【关键发现（l2signed.py 给出）】
把分带链里的 sum_band A 换成 sum_band E（**完全显式**，E_Q = |C_N|/Q，
sum_band E = |C_N| * sum_{Q in band} 1/Q，不需要任何 AP），theta* 只从
0.5550 变到 0.5575 —— 几乎不变。

这说明：尾部上界的**主要质量来自显式主项**，真正待证的只是一个很小的带符号修正

    Corr(theta) := sum_k [ maxU_k * sum_{Q in band_k} D_Q ]

只要 Corr 能被某个定理控住，整条链就在 theta ≈ 0.5575 闭合（低于 BFI 的 4/7）。

【本脚本】
对每个 theta 输出：
  base/|C|   = sum_k maxU_k * sum_{band} E_Q / |C|      （显式）
  Budget/|C| = Allowed - headD2 + 2*AE_tail - E2_tail   （可算，headD2 用实测代表定理）
  Need       = Budget - base                            （Corr 必须不超过它）
  Corr_actual/|C|                                        （实测，用于校准）
  Corr 需要的相对强度：Need / (|C_N| * sum_{band} 1/Q)   （相对主项）
                      Need / sum_tail |D|                （相对 L1 量）
用法：python l2need.py 7 8 9 [nb]
"""
import sys
import numpy as np
from l2theta3 import build


def bands(Qtmp, nb):
    lo, hi = np.log10(Qtmp.min()), np.log10(Qtmp.max())
    if hi - lo < 1e-9:
        return np.zeros(len(Qtmp), int), 1
    edges = np.linspace(lo, hi, nb + 1)
    return np.digitize(np.log10(Qtmp), edges) - 1, nb


def run(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed = (d["nC"], d["Qs"], d["A"], d["E"],
                                  d["D"], d["U"], d["Allowed"])
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| ====="
          % (N, nC, len(Qs), Allowed / nC))
    print("%-8s %-7s %-11s %-11s %-11s %-11s %-9s %-8s %-8s"
          % ("theta", "#tail", "base/|C|", "Budget/|C|", "Need/|C|",
             "Corr_act/|C|", "Need/sE", "Need/s|D|", "判定"))
    for th in (0.500, 0.525, 0.550, 0.5575, 0.565, 0.5714, 0.575, 0.600, 0.625):
        head = Qs <= N ** th
        tt = ~head
        if not tt.any():
            continue
        h = float((D[head] ** 2).sum())
        aet = float((A[tt] * E[tt]).sum()); e2t = float((E[tt] ** 2).sum())
        budget = Allowed - h + 2 * aet - e2t
        idx, nb2 = bands(Qs[tt], nb)
        base = 0.0; corr = 0.0
        for k in range(nb2):
            m = idx == k
            if not m.any():
                continue
            um = float(U[tt][m].max())
            base += um * float(E[tt][m].sum())
            corr += um * float(D[tt][m].sum())
        need = budget - base
        sE = float(E[tt].sum()); sabs = float(np.abs(D[tt]).sum())
        print("%-8.4f %-7d %-11.4f %-11.4f %-11.4f %+11.5f %-9.3f %-8.3f %-8s"
              % (th, int(tt.sum()), base / nC, budget / nC, need / nC, corr / nC,
                 need / sE, need / sabs, "PASS" if corr <= need else "FAIL"))
    print("  Need/sE  = 允许的带符号修正相对尾部主项的比例")
    print("  Need/s|D| = 允许的带符号修正相对尾部 L1 量 sum|D| 的倍数（>1 说明真的能容忍放大）")
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
