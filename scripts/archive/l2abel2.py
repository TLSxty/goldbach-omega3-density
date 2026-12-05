# -*- coding: utf-8 -*-
r"""
l2abel2.py —— Abel 分解 + 带内 Cauchy-Schwarz：把 Corr 压到 sqrt 量级

【链条】
  Corr(theta) = sum_k c_k S_k,   c_k = max_{Q in band k} U_Q（递减）, S_k = sum_{band} D_Q

  ① Abel：Corr = sum_k (c_k - c_{k+1}) T_k + c_K T_K,  T_k = sum_{j<=k} S_j
     若 T_k 同号且 c_k 递减，则 |Corr| <= c_0 * max_k |T_k|
  ② 带内 CS：S_k^2 <= K_k * sum_{band} D_Q^2  （K_k = 带内 Q 个数）
  ③ 于是 |T_k| <= sum_{j<=k} sqrt(K_j * W_j),  W_j = sum_{band j} D_Q^2（带内第二矩）

  本脚本用**实测 W_j** 代表「带内第二矩已被定理给出」，检验整条链是否闭合；
  再单独报告 W_j 相对「全类第二矩」的比例，用于判断现成 BDH 定理够不够。

用法：python l2abel2.py 7 8 9 [nb]
"""
import sys
import numpy as np
from l2theta3 import build


def run(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed = (d["nC"], d["Qs"], d["A"], d["E"],
                                  d["D"], d["U"], d["Allowed"])
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| ====="
          % (N, nC, len(Qs), Allowed / nC))
    print("%-8s %-7s %-11s %-11s %-11s %-11s %-9s"
          % ("theta", "#tail", "Corr_act", "Need", "Abel*CS", "Abel*maxT", "判定"))
    for th in (0.500, 0.525, 0.550, 0.5575, 0.5714, 0.600, 0.625):
        tt = Qs > N ** th
        if not tt.any():
            continue
        Qt, Dt, Et, Ut, At = Qs[tt], D[tt], E[tt], U[tt], A[tt]
        lo, hi = np.log10(Qt.min()), np.log10(Qt.max())
        edges = np.linspace(lo, hi, nb + 1)
        idx = np.digitize(np.log10(Qt), edges) - 1
        c, S, W, K = [], [], [], []
        for k in range(nb):
            m = idx == k
            if not m.any():
                continue
            c.append(float(Ut[m].max()))
            S.append(float(Dt[m].sum()))
            W.append(float((Dt[m] ** 2).sum()))
            K.append(int(m.sum()))
        c, S, W, K = np.array(c), np.array(S), np.array(W), np.array(K)
        # ① Abel 严格界（T 同号 + c 递减）
        T = np.cumsum(S)
        abel = float((c[:-1] - c[1:]) @ T[:-1]) + float(c[-1] * T[-1])
        # ②+③ 带内 CS 上界
        cs_terms = np.sqrt(K * W)
        abel_cs = c[0] * float(cs_terms.sum())
        abel_maxt = c[0] * float(np.abs(T).max())
        # Need
        head = ~tt
        h = float((D[head] ** 2).sum())
        aet = float((At * Et).sum()); e2t = float((Et ** 2).sum())
        base = 0.0
        for k in range(nb):
            m = idx == k
            if m.any():
                base += float(Ut[m].max()) * float(Et[m].sum())
        need = Allowed - h + 2 * aet - e2t - base
        print("%-8.4f %-7d %-11.6f %-11.4f %-11.4f %-11.4f %-9s"
              % (th, int(tt.sum()), abel / nC, need / nC,
                 abel_cs / nC, abel_maxt / nC,
                 "PASS" if abel_cs <= need else "FAIL"))
    print("  Corr_act/Need/Abel*CS 均以 |C| 为单位；Abel*CS <= Need 即整条链闭合")
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
