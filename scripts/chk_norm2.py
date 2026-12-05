# -*- coding: utf-8 -*-
"""直接数值积分验证 J_k(n)，不使用任何降维闭式。
J_k(n) = (1/k!) * ∫_{D_k} Π_{i<k} du_i / ( u_i * (1 - Σu_i) )
D_k: u_i >= 1/n, Σ_{i<k} u_i <= 1 - 1/n
"""
import mpmath as mp

mp.mp.dps = 30


def integrand(u):
    n = len(u)
    s = sum(u)
    w = 1 - s
    p = 1
    for x in u:
        p *= x
    return 1 / (p * w)


def Jk_direct(k, n):
    if k == 1:
        return mp.mpf(1)
    a = mp.mpf(1) / n
    b = mp.mpf(1) - mp.mpf(1) / n
    m = k - 1                      # 变量个数
    cap = b - (m - 1) * a          # 每个变量的有效上限（剩下至少 m-1 个各取 a）

    # 递归积分，显式给出每一层的上限
    def rec(idx, acc, upper):
        if idx == m - 1:
            return mp.quad(lambda x: integrand(acc + [x]), [a, upper])
        return mp.quad(lambda x: rec(idx + 1, acc + [x], upper - (x - a)), [a, upper])

    val = rec(0, [], cap)
    for j in range(2, k + 1):
        val /= j
    return val


def uomega_num(u, n_int=4000):
    """u*omega(u) 用延迟微分方程数值积分，w(1..2]=1, w'(u)=w(u-1)/(u-1)。"""
    u = mp.mpf(u)
    if u <= 2:
        return mp.mpf(1)
    knots = [mp.mpf(2)]
    j = 3
    while j <= u:
        knots.append(mp.mpf(j))
        j += 1
    if knots[-1] != u:
        knots.append(u)
    tot = mp.mpf(1)
    for lo, hi in zip(knots[:-1], knots[1:]):
        tot += mp.quad(lambda x: uomega_num(x - 1, n_int) / (x - 1), [lo, hi])
    return tot


if __name__ == "__main__":
    print("=" * 74)
    print("直接数值积分  J_k(n)   与   Σ_{k<=n} J_k(n) =?= n*omega(n)")
    print("=" * 74)
    for n in (3, 4, 5):
        Js = []
        print(f"\n--- n = {n} ---")
        for k in range(1, n + 1):
            v = Jk_direct(k, n)
            Js.append(v)
            print(f"   J_{k}({n}) = {mp.nstr(v, 24)}")
        S = sum(Js)
        R = uomega_num(n)
        print(f"   Σ        = {mp.nstr(S, 24)}")
        print(f"   n*omega  = {mp.nstr(R, 24)}")
        rel = abs(S - R) / abs(R)
        print(f"   相对差   = {mp.nstr(rel, 8)}   {'一致' if rel < mp.mpf('1e-10') else '<!> 不一致'}")
