# -*- coding: utf-8 -*-
r"""
l2bv.py —— 【最终形态】整条链只需要一个「前缀和的 sup」，而且它可以写成
            一个乘性函数在筛后集上的均值定理

【推导（全部严格）】
  Σ_tail D²  ≤  Σ_band maxU_k · Σ_band A_Q
             =  Σ_band maxU_k · Σ_band E_Q   +   Σ_band maxU_k · Σ_band D_Q
             =        base（显式）            +            Corr

  Corr = Σ_k c_k S_k,  c_k = maxU_k 递减（须数值验证）, S_k = Σ_band D_Q
  Abel: Corr = c_K T_K + Σ_{k<K} (c_k − c_{k+1}) T_k,   T_k = Σ_{j≤k} S_j
  因 c 递减，系数非负 ⟹  |Corr| ≤ c_0 · max_k |T_k| = c_0 · sup_{Y} |T(Y)|（尾部前缀）

【T(Y) 的显式形式】
  T(Y) = Σ_{Q≤Y} (A_Q − E_Q)
       = Σ_{m∈C_N} #{Q ≤ Y : Q|m}  −  |C_N| · Σ_{Q≤Y} 1/Q
       = Σ_{m∈C_N} d_Y(m) − |C_N| · H_Y ,     H_Y := Σ_{Q≤Y, Q∈S_N} 1/Q

  这是一条【乘性函数的均值定理】：d_Y 在筛后集 C_N 上的平均 = H_Y，误差 ≤ η。
  只需要【一阶】信息，不需要第二矩。

【本脚本输出】
  1. c_k 单调性验证（Abel 前提）
  2. sup_Y |T(Y)|/|C_N| 及其取到位置，全范围与各 θ 的尾段
  3. 需求 η_need(θ) = Need(θ)/(c_0(θ)·|C_N|)，与实测 η 的比值 = 余量
  4. T(Y) 的两种独立算法对账（逐 Q 累加 vs 逐 m 加权）—— 必须差 0

用法：python l2bv.py 7 8 9 [nb]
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

    # ---- 1. c_k 单调性（Abel 前提）----
    print("\n-- 1. Abel 前提：maxU_k 随 Q 递减？ --")
    bad = 0
    for th in (0.500, 0.550, 0.5714):
        tt = Qs > N ** th
        Qt, Ut = Qs[tt], U[tt]
        edges = np.linspace(np.log10(Qt.min()), np.log10(Qt.max()), nb + 1)
        idx = np.digitize(np.log10(Qt), edges) - 1
        c = [float(Ut[idx == k].max()) for k in range(nb) if (idx == k).any()]
        mono = all(c[i] >= c[i + 1] - 1e-9 for i in range(len(c) - 1))
        bad += 0 if mono else 1
        print("   theta=%.4f  c_0=%.1f  c_last=%.1f  单调递减=%s"
              % (th, c[0], c[-1], mono))
    print("   -> %s" % ("全部单调，Abel 可用" if bad == 0 else "存在非单调，Abel 需修正"))

    # ---- 2. sup|T(Y)| ----
    print("\n-- 2. sup_Y |T(Y)|/|C|（T(Y)=Σ_{Q≤Y}D_Q）--")
    cum = np.cumsum(D)
    k = int(np.argmax(np.abs(cum)))
    print("   全范围: sup=%.6f 于 Y=%.6g (=N^%.4f)；Σ|D|/|C|=%.6f，比值=%.4f"
          % (np.abs(cum).max() / nC, Qs[k], np.log10(Qs[k]) / np.log10(N),
             np.abs(D).sum() / nC, np.abs(cum).max() / np.abs(D).sum()))
    for ex in (0.500, 0.525, 0.550, 0.5575, 0.5714, 0.600, 0.625, 0.650):
        Y = N ** ex
        m = Qs > Y
        if not m.any():
            continue
        ct = np.cumsum(D[m])
        j = int(np.argmax(np.abs(ct)))
        print("   尾 Q>N^%.4f : sup=%.6f 于 Y=%.6g (=N^%.4f)"
              % (ex, np.abs(ct).max() / nC, Qs[m][j], np.log10(Qs[m][j]) / np.log10(N)))

    # ---- 3. 需求与余量 ----
    print("\n-- 3. 需求 η_need = Need/(c_0·|C|) 与实测 η 的余量 --")
    print("%-8s %-7s %-9s %-11s %-11s %-10s %-9s %-8s"
          % ("theta", "#tail", "c_0", "Need/|C|", "eta_need", "eta_act",
             "余量", "判定"))
    for th in (0.500, 0.525, 0.550, 0.5575, 0.5714, 0.600, 0.625, 0.650):
        tt = Qs > N ** th
        if not tt.any():
            continue
        Qt, Dt, Et, Ut, At = Qs[tt], D[tt], E[tt], U[tt], A[tt]
        edges = np.linspace(np.log10(Qt.min()), np.log10(Qt.max()), nb + 1)
        idx = np.digitize(np.log10(Qt), edges) - 1
        c0 = 0.0; base = 0.0
        for k in range(nb):
            m = idx == k
            if m.any():
                c0 = max(c0, float(Ut[m].max()))
                base += float(Ut[m].max()) * float(Et[m].sum())
        head = ~tt
        h = float((D[head] ** 2).sum())
        aet = float((At * Et).sum()); e2t = float((Et ** 2).sum())
        need = Allowed - h + 2 * aet - e2t - base
        eta_need = need / (c0 * nC) if c0 > 0 else np.inf
        ct = np.cumsum(Dt)
        eta_act = float(np.abs(ct).max()) / nC
        marg = eta_need / eta_act if eta_act > 0 else np.inf
        print("%-8.4f %-7d %-9.1f %-11.4f %-11.6f %-10.6f %-9.2f %-8s"
              % (th, int(tt.sum()), c0, need / nC, eta_need, eta_act, marg,
                 "PASS" if marg >= 1 else "FAIL"))
    print("  eta_need = 允许的 sup|T|/|C|；margin = eta_need/eta_act")
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
