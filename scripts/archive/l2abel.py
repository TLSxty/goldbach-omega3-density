# -*- coding: utf-8 -*-
r"""
l2abel.py —— 把「分带带符号修正」化成「前缀和」：Abel 求和

【动机】
l2need.py 给出 Corr(theta) = sum_k maxU_k * S_k，其中 S_k = sum_{Q in band k} D_Q。
maxU_k 随 Q 单调下降。做 Abel（分部求和）：

    Corr = sum_k c_k S_k
         = sum_{k=0}^{K-1} (c_k - c_{k+1}) * T_k  +  c_K * T_{K-1},
    T_k := sum_{j<=k} S_j = sum_{Q <= Y_k} D_Q     （前缀和）

所以真正需要的不是「每个带的和」，而是**前缀和** T(Y) = sum_{Q <= Y} D_Q。
而前缀和正是 BV / BFI 型定理的形状（对不超过某水平的全部模数求和的绝对界）。

【本脚本输出】
1. 对每个 theta：Corr 分解到 (c_k - c_{k+1}) * |T_k| 上，给出各 T_k 的实测值；
2. T(Y) 随 Y 的曲线（按对数等距采样），以及它相对 |C_N|、相对 sum|D| 的量级；
3. 反解：在 BV 覆盖区（Y <= N^{1/2}）如果 T 直接被定理控住（取实测代表定理），
   剩下的部分需要多强。

用法：python l2abel.py 7 8 9 [nb]
"""
import sys
import numpy as np
from l2theta3 import build


def run(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed = (d["nC"], d["Qs"], d["A"], d["E"],
                                  d["D"], d["U"], d["Allowed"])
    o = np.argsort(Qs)
    Qs, A, E, D, U = Qs[o], A[o], E[o], D[o], U[o]
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| ====="
          % (N, nC, len(Qs), Allowed / nC))

    # ---- 1. 前缀和 T(Y) 曲线 ----
    cum = np.cumsum(D)
    print("\n-- T(Y) = sum_{Q<=Y} D_Q 曲线 --")
    print("%-10s %-12s %-12s %-12s" % ("Y", "Y/N^0.5", "T(Y)/|C|", "T(Y)/sum|D|"))
    sabs = float(np.abs(D).sum())
    for ex in (0.500, 0.520, 0.540, 0.560, 0.575, 0.600, 0.625, 0.650, 0.675):
        Y = N ** ex
        k = np.searchsorted(Qs, Y, side="right") - 1
        if k < 0:
            continue
        print("%-10.4g %-12.3f %+12.6f %+12.4f"
              % (Y, ex / 0.5, cum[k] / nC, cum[k] / sabs))

    # ---- 2. Abel 分解 ----
    print("\n-- Abel 分解：Corr = sum (c_k - c_{k+1}) * T_k + c_last * T_last --")
    print("%-8s %-7s %-10s %-13s %-13s %-10s %-9s"
          % ("theta", "#tail", "maxU_tail", "Corr_act/|C|", "Abel/|C|", "Need/|C|", "判定"))
    for th in (0.500, 0.525, 0.550, 0.5575, 0.5714, 0.600, 0.625):
        tt = Qs > N ** th
        if not tt.any():
            continue
        Qt, Dt, Et, Ut, At = Qs[tt], D[tt], E[tt], U[tt], A[tt]
        lo, hi = np.log10(Qt.min()), np.log10(Qt.max())
        edges = np.linspace(lo, hi, nb + 1)
        idx = np.digitize(np.log10(Qt), edges) - 1
        c, S = [], []
        for k in range(nb):
            m = idx == k
            if not m.any():
                continue
            c.append(float(Ut[m].max())); S.append(float(Dt[m].sum()))
        c, S = np.array(c), np.array(S)
        corr_direct = float((c * S).sum())
        T = np.cumsum(S)
        abel = float((c[:-1] - c[1:]) @ T[:-1]) + float(c[-1] * T[-1])
        # Need（与 l2need.py 同口径）
        head = ~tt
        h = float((D[head] ** 2).sum())
        aet = float((At * Et).sum()); e2t = float((Et ** 2).sum())
        base = 0.0
        for k in range(nb):
            m = idx == k
            if m.any():
                base += float(Ut[m].max()) * float(Et[m].sum())
        needv = Allowed - h + 2 * aet - e2t - base
        print("%-8.4f %-7d %-10.1f %-13.6f %-13.6f %-10.4f %-9s"
              % (th, int(tt.sum()), c.max(), corr_direct / nC, abel / nC,
                 needv / nC, "PASS" if abel <= needv else "FAIL"))
    print("  （Corr_act 与 Abel 应几乎相等，差 = Abel 恒等式校验）")
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
