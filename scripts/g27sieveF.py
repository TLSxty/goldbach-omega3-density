# -*- coding: utf-8 -*-
"""
g27sieveF.py —— 线性筛函数 F(u), f(u) 的严格数值（修正 ODE 的延滞）

正确微分-差分方程（Iwaniec《Almost Primes》/ Diamond-Halberstam）：
    (u F(u))' = F(u-1),   F(u) = 2e^g/u        (1 <= u <= 3)
    (u f(u))' = f(u-1),   f(u) = 0              (u <= 2)
                          f(u) = 2e^g ln(u-1)/u (2 <= u <= 4)

注意右边是 F(u-1) 而不是 F(u)。g26final.py 把延滞写错了（用了 G(s)/s），
导致 F(5) 被算成 1.424858（真值约 1.2486）。

解法：在网格上逐步积分。u 每增加 h，需要 u-1-h 处的值，而那里已经算过。
"""
import numpy as np

EG = 0.5772156649015329
C0 = 2.0 * np.exp(EG)


def solve(h=1e-5, UMAX=8.0):
    n = int((UMAX - 1.0) / h) + 1
    u = np.linspace(1.0, UMAX, n)
    F = np.zeros(n)
    f = np.zeros(n)
    lag = int(round(1.0 / h))          # u-1 对应的下标偏移

    # 解析段
    for i in range(n):
        ui = u[i]
        if ui <= 3.0:
            F[i] = C0 / ui
        if ui <= 2.0:
            f[i] = 0.0
        elif ui <= 4.0:
            f[i] = C0 * np.log(ui - 1.0) / ui

    # F: u>3，G(u)=uF(u)，G'(u)=F(u-1)
    i0 = int(np.searchsorted(u, 3.0))
    for i in range(i0 + 1, n):
        # G[i] = G[i-1] + h * F[i-1-lag]  (中点校正)
        Gp = u[i - 1] * F[i - 1]
        Fp = F[i - 1 - lag]
        Gn = Gp + 0.5 * h * (Fp + F[i - 2 - lag] if i - 2 - lag >= 0 else Fp)
        F[i] = Gn / u[i]

    # f: u>4，H(u)=uf(u)，H'(u)=f(u-1)
    i1 = int(np.searchsorted(u, 4.0))
    for i in range(i1 + 1, n):
        Hp = u[i - 1] * f[i - 1]
        fp = f[i - 1 - lag]
        fp2 = f[i - 2 - lag] if i - 2 - lag >= 0 else fp
        Hn = Hp + 0.5 * h * (fp + fp2)
        f[i] = Hn / u[i]

    return u, F, f


def val(u, arr, x):
    i = int(np.searchsorted(u, x))
    return arr[min(i, len(arr) - 1)]


def main():
    u, F, f = solve()
    print("2e^gamma = %.9f" % C0)
    print()
    print("  u        F(u)        f(u)")
    for x in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 8.0):
        print("  %.2f    %.6f    %.6f" % (x, val(u, F, x), val(u, f, x)))
    print()

    # 解析校验：F(4) 应有闭式 C0(1+ln(3/2))/4
    F4 = C0 * (1.0 + np.log(1.5)) / 4.0
    print("F(4) 闭式 = %.6f   数值 = %.6f" % (F4, val(u, F, 4.0)))
    f4 = C0 * np.log(3.0) / 4.0
    print("f(4) 闭式 = %.6f   数值 = %.6f" % (f4, val(u, f, 4.0)))
    print()

    F5 = val(u, F, 5.0)
    f5 = val(u, f, 5.0)
    P3 = 0.4059391580 / 2.8069547609
    print("F(5) = %.6f   f(5) = %.6f" % (F5, f5))
    print("P3   = %.8f" % P3)
    print("界   = P3*F(5)/f(5) = %.6f" % (P3 * F5 / f5))
    print("目标 = 0.30   余量 = %.4f  %s"
          % (0.30 / (P3 * F5 / f5), "PASS" if P3 * F5 / f5 <= 0.30 else "FAIL"))
    print("临界 P3 = 0.30*f(5)/F(5) = %.6f  (实际 %.6f, 余量 %.2f%%)"
          % (0.30 * f5 / F5, P3, 100 * (0.30 * f5 / F5 / P3 - 1)))


if __name__ == "__main__":
    main()
