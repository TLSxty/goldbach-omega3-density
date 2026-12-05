# -*- coding: utf-8 -*-
r"""
l2signed.py —— 只用"带符号的 sum D"（而非 sum|D|）来闭合分带链

【逻辑】
分带链需要 sum_{Q in band} A_Q。恒等式

    sum_band A = sum_band E + sum_band D

后一项是**带符号**的。BV/BFI 型定理给 sum|D| 的界对本题弱约 3000 倍（见 l2ledger2），
但 sum D（带符号）通常远小于 sum|D|，因为误差项在 Q 之间大量抵消。

本脚本量化三件事：
  (1) sum D / sum|D| 的实际比值（抵消程度），按 tail 与分带看
  (2) 若把 sum_band A 换成 sum_band E + S（S 是 sum_band D 的可证上界），
      需要 S 小到什么程度才能让 theta* <= 0.575
  (3) 反之，实测 sum_band D 直接代入后 theta* 是多少

用法：python l2signed.py 7 8 [nb]
"""
import sys
import numpy as np
from l2theta3 import build


def band_sum(Qtmp, Vtmp, nb):
    """sum_band(Vmax * sum V) 的通用版；这里只做 band 划分返回索引"""
    lo, hi = np.log10(Qtmp.min()), np.log10(Qtmp.max())
    edges = np.linspace(lo, hi, nb + 1)
    return np.digitize(np.log10(Qtmp), edges) - 1


def run(N, nb=32):
    d = build(N, 1.0)
    nC, Qs, A, E, D, U, Allowed = (d["nC"], d["Qs"], d["A"], d["E"],
                                  d["D"], d["U"], d["Allowed"])
    print("\n===== N=%d |C|=%d #Q=%d Allowed=%.4f|C| ====="
          % (N, nC, len(Qs), Allowed / nC))
    # (1) 抵消程度
    for th in (0.50, 0.55, 0.575, 0.60, 0.625):
        t = Qs > N ** th
        sD = float(D[t].sum()); sabs = float(np.abs(D[t]).sum())
        sE = float(E[t].sum())
        print("  theta=%.3f #tail=%-6d sumD/|C|=%+9.6f  sum|D|/|C|=%8.6f  抵消=%6.2f 倍"
              % (th, int(t.sum()), sD / nC, sabs / nC,
                 (sabs / max(abs(sD), 1e-12))))

    # (2)(3) 三种 sum_band A 的取法
    print("\n  --- theta* 对比 ---")
    labels = [
        ("sum_band A (实测)          ", "A"),
        ("sum_band E (主项, 可证)     ", "E"),
        ("sum_band E + sum_band D(实测)", "ED"),
        ("sum_band U (R2 最松)        ", "U"),
    ]
    for name, mode in labels:
        best = None; best_ratio = None
        for th in np.arange(0.500, 0.676, 0.0025):
            head = Qs <= N ** th
            h = float((D[head] ** 2).sum())
            tt = ~head
            Q2 = Qs[tt]; U2 = U[tt]
            idx = band_sum(Q2, U2, nb)
            tot_band = 0.0
            for k in range(nb):
                m = idx == k
                if not m.any():
                    continue
                if mode == "A":
                    s = A[tt][m].sum()
                elif mode == "E":
                    s = E[tt][m].sum()
                elif mode == "ED":
                    s = E[tt][m].sum() + D[tt][m].sum()
                else:
                    s = U[tt][m].sum()
                tot_band += float(U2[m].max() * s)
            aet = float((A[tt] * E[tt]).sum()); e2t = float((E[tt] ** 2).sum())
            tot = h + tot_band - 2 * aet + e2t
            if tot <= Allowed:
                best = th; best_ratio = tot / Allowed
                break
        print("  %s -> theta* = %-8s (ratio=%.4f)"
              % (name, ("%.4f" % best) if best else ">0.675",
                 best_ratio if best_ratio else float("nan")))

    # (4) 反解：若 sum_band A = sum_band E + S_k * sum_band|D|，S_k 多大才够
    print("\n  --- 反解：允许的 sum_band D 相对 sum_band|D| 的比例上限 ---")
    for th in (0.55, 0.575, 0.60):
        head = Qs <= N ** th
        h = float((D[head] ** 2).sum())
        tt = ~head
        Q2 = Qs[tt]; U2 = U[tt]; E2 = E[tt]; D2 = D[tt]
        idx = band_sum(Q2, U2, nb)
        # 需要 tot_band <= Allowed - h + 2aet - e2t
        aet = float((A[tt] * E[tt]).sum()); e2t = float((E[tt] ** 2).sum())
        budget = Allowed - h + 2 * aet - e2t
        # 设 sum_band A = sum_band E + r * sum_band|D|，r 未知，解 r
        base = 0.0; slope = 0.0
        for k in range(nb):
            m = idx == k
            if not m.any():
                continue
            Umax = float(U2[m].max())
            base += Umax * E2[m].sum()
            slope += Umax * float(np.abs(D2[m]).sum())
        r = (budget - base) / slope if slope > 0 else float("nan")
        print("    theta=%.3f  base/|C|=%.4f slope/|C|=%.4f -> 允许 r = %.4f"
              % (th, base / nC, slope / nC, r))
    return None


if __name__ == "__main__":
    args = sys.argv[1:]
    nb = int(args[-1]) if len(args) > 1 and args[-1].isdigit() else 32
    for e in (args[:-1] if len(args) > 1 else args or ["8"]):
        run(10 ** int(e), nb)
