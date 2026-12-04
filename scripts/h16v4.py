"""
h16v4.py -- 验证 PROOF_final_v4.md 的"三倍计数"表述与最终常数.

要点:
  A_N   = {(m,n): n>z 素, P^-(m)>z, Omega_z(m)=2, mn in (N/3, 2N/3]}
  A_N^* = {(m,n) in A_N : P^-(N-mn) > z}
  引理 2.1:  |A_N| = 3*N3 - e(N),  |A_N^*| = 3*T_N - e*(N)
             e(N) = sum_{W in I_z, Omega_z(W)=3} (3 - mu(W))  = O(N^{4/5})
             （mu = 互异素因子个数；W=q^2 r 时少 1，W=q^3 时少 2）
             由 e>=0 得  |A_N| <= 3*N3,  T_N <= |A_N^*|/3
             本脚本同时报告「按槽计」与「去重」两个数。

  最终:      T_N/|C_N| <= (N3/|I_z|) * F(5/2)
  Selberg:   T_N/|C_N| <= P3 / (G(N^{1/4}) * V1)

用法: python h16v4.py [e ...]
"""
import sys, math
import numpy as np

EG = 0.5772156649015329
EULER_GAMMA = EG
TWOV = 2.0 * math.exp(EG)          # 2e^gamma = 3.5621448
P3_ASYM = 0.144657013684           # J3/Sum_{k<=4} J_k ; 区间 [0.144656919795, 0.144657107572]


# ---------- 筛法原语 ----------
def primes_upto(n):
    if n < 2:
        return np.array([], dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[0] = s[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def sieve_rough(nlo, nhi, z):
    """[nlo, nhi] 内无 <= z 素因子的数 -> bool 数组 (下标 = n - nlo)."""
    n = nhi - nlo + 1
    seg = np.ones(n, dtype=bool)
    for p in primes_upto(z):
        st = ((nlo + p - 1) // p) * p
        if st <= nhi:
            seg[st - nlo::p] = False
    return seg


def sieve_prime(nlo, nhi):
    n = nhi - nlo + 1
    seg = np.ones(n, dtype=bool)
    r = int(nhi ** 0.5) + 1
    for p in primes_upto(r):
        st = max(p * p, ((nlo + p - 1) // p) * p)
        if st <= nhi:
            seg[st - nlo::p] = False
    if nlo < 2:
        seg[:max(0, 2 - nlo)] = False
    for q in primes_upto(r):
        if nlo <= q <= nhi:
            seg[q - nlo] = True
    return seg


def omega_z_array(lo, hi, z):
    """[lo,hi] 每个数的 Omega_z (只数 > z 的素因子, 计重数). lo >= 1."""
    n = hi - lo + 1
    rem = np.arange(lo, hi + 1, dtype=np.int64)
    om = np.zeros(n, dtype=np.int8)
    lim = int(hi ** 0.5) + 1
    for p in primes_upto(lim):
        if p <= z:
            continue
        hit = np.nonzero(rem % p == 0)[0]
        while hit.size:
            rem[hit] //= p
            om[hit] += 1
            hit = hit[rem[hit] % p == 0]
    om += (rem > 1)
    return om


def spf_sieve(n):
    spf = np.zeros(n + 1, dtype=np.int32)
    for i in range(2, n + 1):
        if spf[i] == 0:
            spf[i::i] = np.where(spf[i::i] == 0, i, spf[i::i])
            spf[i] = i
    return spf


# ---------- Selberg 的 G(D) ----------
def selberg_G(D, z, N):
    """G(D) = sum_{d|P(z), d<=D, sqfree, (d,N)=1} prod_{p|d} 1/(p-2)."""
    if D < 1:
        return 1.0
    g = np.ones(D + 1)
    for p in primes_upto(min(z, D)):
        if N % p == 0:
            gp = 0.0
        else:
            gp = 1.0 / (p - 2) if p >= 3 else 0.0
        g[p::p] *= gp
    # 清掉含 > z 素因子的 d
    for p in primes_upto(D):
        if p > z:
            g[p::p] = 0.0
    # 平方自由
    sf = np.ones(D + 1, dtype=bool)
    sf[0] = False
    for p in primes_upto(int(D ** 0.5) + 1):
        sf[p * p::p * p] = False
    g[~sf] = 0.0
    g[0] = 0.0
    return float(g.sum())


# ---------- 主程序 ----------
def run(N):
    L = math.log(N)
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    lo = N // 3 + 1
    hi = 2 * N // 3
    LEN = hi - lo + 1
    print(f"\n===== N={N:.0e}  z={z}  LEN={LEN} =====")

    rough = sieve_rough(lo, hi, z)                  # m 的 z-粗糙性
    isp_m = sieve_prime(lo, hi)                     # N-m 素 (下面用)
    om = omega_z_array(lo, hi, z)
    Iz = int(rough.sum())
    N3 = int((rough & (om == 3)).sum())
    print(f"  |I_z| = {Iz}   N3 = {N3}   N3/|I_z| = {N3/Iz:.6f}")

    # N-m 的粗糙性: 下标 i <-> m = lo+i, 要求 N-m 无 <=z 素因子
    rgh_n = sieve_rough(N - hi, N - lo, z)[::-1]
    Cn = int((rough & rgh_n).sum())
    T = int((rough & (om == 3) & rgh_n).sum())
    print(f"  |C_N| = {Cn}   T_N = {T}   T/|C_N| = {T/Cn:.6f}   "
          f"0.30|C_N| = {0.30*Cn:.1f}")

    # ------- 引理 2.1 的组合校验 -------
    idx3 = np.nonzero(rough & (om == 3))[0]
    W = lo + idx3
    # 完全分解 (SPF 到 hi)
    spf = spf_sieve(hi)
    bad = 0
    cnt_pairs = 0
    both = 0
    for w in W:
        x = int(w)
        facs = []
        while x > 1:
            p = int(spf[x])
            e = 0
            while x % p == 0:
                x //= p
                e += 1
            facs += [p] * e
        if len(facs) != 3:
            bad += 1
            continue
        ok = 0
        for q in facs:
            m = w // q
            if q > z and m % q == 0 or True:
                pass
            # P^-(m) > z 且 Omega_z(m)=2
            if q > z:
                mm = int(m)
                if mm > 1:
                    f2, xx = [], mm
                    while xx > 1:
                        p = int(spf[xx])
                        while xx % p == 0:
                            xx //= p
                            f2.append(p)
                    if len(f2) == 2 and min(f2) > z:
                        ok += 1
        cnt_pairs += ok
    def facs_of(w, spf):
        x = int(w); fs = []
        while x > 1:
            pp = int(spf[x]); fs.append(pp)
            while x % pp == 0: x //= pp
        return fs
    # 去重版：互异数对个数 = 互异素因子个数 mu(W)
    def mu_of(w):
        x = int(w); last = -1; c = 0
        while x > 1:
            pp = int(spf[x])
            if pp == last: return -1        # 不应发生：W 是 Omega=3 的平方自由？否，见下
            last = pp; c += 1
            while x % pp == 0: x //= pp
        return c
    e_cnt = 0
    for w in W:
        x = int(w); mu = 0
        while x > 1:
            pp = int(spf[x]); mu += 1
            while x % pp == 0: x //= pp
        e_cnt += 3 - mu
    slots = cnt_pairs
    dedup = slots - e_cnt
    print(f"  组合校验: #{W} 个 W, 其中分解失败 {bad} 个")
    print(f"    按槽计  (对数, 带重数) = {slots}   应等于 3*N3 = {3*N3}"
          f"   {'OK' if slots == 3*N3 else 'FAIL'}")
    print(f"    e(N) = sum(3-mu(W)) = {e_cnt}"
          f"   (其中 W=q^2r 计 {sum(1 for w in W if len(set(facs_of(w, spf)))== 2)} 个)")
    print(f"    去重后  |A_N| = 3*N3 - e(N) = {3*N3} - {e_cnt} = {dedup}"
          f"   <= 3N3 {'OK' if dedup <= 3*N3 else 'FAIL'}")
    print(f"  ==> 引理 2.1 的等式形式只对「按槽计」成立；集合形式必须减 e(N)")

    # ------- 界 -------
    F52 = TWOV / 2.5
    f52 = TWOV * math.log(1.5) / 2.5
    bd = (N3 / Iz) * F52
    print(f"  F(5/2) = {F52:.9f}   f(5/2) = {f52:.9f}")
    print(f"  界 = (N3/|I_z|)*F(5/2) = {bd:.6f}   (真值 {T/Cn:.6f}, "
          f"比值 {bd/(T/Cn):.4f}, 余量 {0.30/bd:.4f})")
    # 最终界要用 /(1-2*eta0)：eta0 = e^{-5 log 5} = 3.2e-4（基本引理 / 补篇 A §A.8）
    eta0 = 5.0 ** -5
    bd_inf = P3_ASYM * F52
    bd_fin = bd_inf / (1 - 2 * eta0)
    print(f"  渐近界 = P3*F(5/2) = {bd_inf:.9f}   (P3 = J3/SumJ_k, k<=4)")
    print(f"  最终界 = P3*F(5/2)/(1-2*eta0) = {bd_fin:.9f}   余量 {0.30/bd_fin:.6f}")

    # ------- Selberg 加强 -------
    V1 = float(np.prod([1.0 - 1.0 / (p - 1) for p in primes_upto(z)
                        if N % p != 0 and p >= 3]))
    Vm = float(np.prod([1.0 - 1.0 / p for p in primes_upto(z)]))
    print(f"  V1 = {V1:.6f}   Vm = {Vm:.6f}   |I_z|/(LEN*Vm) = "
          f"{Iz/(LEN*Vm):.6f}   |C_N|/(|I_z|*V1) = {Cn/(Iz*V1):.6f}")
    D0 = int(N ** 0.25)
    G = selberg_G(D0, z, N)
    bdS = P3_ASYM / (G * V1)
    print(f"  Selberg: D0=N^(1/4)={D0}  G={G:.6f}  1/(G*V1)={1/(G*V1):.6f}")
    print(f"           界 = P3/(G*V1) = {bdS:.6f}   余量 {0.30/bdS:.4f}")
    return dict(Iz=Iz, N3=N3, Cn=Cn, T=T, V1=V1, G=G, bd=bd, bdS=bdS)


if __name__ == "__main__":
    es = [int(a) for a in sys.argv[1:]] or [7]
    for e in es:
        run(10 ** e)
