"""
l2final8.py —— 验证纯组合路线的三条支柱

支柱 1（算术，可手证）：Omega_z(m) <= 4 恒成立。
    因 z = floor(N^(1/5))，5 个 >z 的素因子之积 > z^5 > N > 2N/3 > m。

支柱 2（精确判据，已验证）：Omega_z = 3 时
    d_S(m) = 1 + [q3 < t*q2] + [q3 < t*q1],  t = (2N/3)/m
    可证上界 d_S(m) <= 1 + [q3 < 2*q2] + [q3 < 2*q1] <= 3。

支柱 3（组合账本）：
    Sigma_Q A_Q <= N3 + A2 + A1 + 6*N4   <= 0.30 * nC ?

本脚本用最大精度重算，并给出误差容限。

用法：python l2final8.py 7 8
"""
import sys
from math import isqrt
import numpy as np

sys.path.insert(0, r"D:\goldbach")
from l2theta3 import primes_upto  # noqa: E402


def build(N):
    z = int(N ** 0.2)
    while (z + 1) ** 5 <= N:
        z += 1
    while z ** 5 > N:
        z -= 1
    LO, HI = N // 3 + 1, 2 * N // 3
    s = np.ones(HI + 1, bool)
    s[:2] = False
    for p in range(2, isqrt(HI) + 1):
        if s[p]:
            s[p * p::p] = False
    mv = np.arange(LO, HI + 1)
    rgh = np.ones(mv.size, bool)
    for p in primes_upto(z):
        rgh[mv % p == 0] = False
    Cm = rgh & s[N - mv]
    return dict(N=N, z=z, mv=mv, rgh=rgh, Cm=Cm,
                nR=int(rgh.sum()), nC=int(Cm.sum()))


def bigfac(x, z, pm):
    out = []
    for p in pm:
        if p <= z:
            continue
        if p * p > x:
            break
        while x % p == 0:
            out.append(p)
            x //= p
    if x > 1:
        out.append(x)
    return out


def run(N):
    d = build(N)
    z, mv, rgh, Cm = d["z"], d["mv"], d["rgh"], d["Cm"]
    nR, nC = d["nR"], d["nC"]
    pm = primes_upto(int((2 * N / 3) ** 0.5) + 2)
    thr = 2.0 * N / 3.0

    print(f"\n{'='*70}")
    print(f"N={N:.0e}  z={z}  z^5={z**5:.3e}  2N/3={thr:.3e}"
          f"  (z+1)^5={(z+1)**5:.3e}")
    print(f"nR={nR}  nC={nC}  density={nC/nR:.6f}")

    cnt = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    sumdS = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    maxdS = {1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    O3a2 = O3a1 = 0
    viol_exact = 0
    viol_bound = 0

    for i in np.nonzero(Cm)[0].tolist():
        m = int(mv[i])
        f = bigfac(m, z, pm)
        r = len(f)
        cnt[r] = cnt.get(r, 0) + 1
        if r >= 5:
            continue
        f.sort()
        ds = 0
        for a in range(r):
            for b in range(a + 1, r):
                if f[a] * f[b] * f[b] < thr:
                    ds += 1
        sumdS[r] += ds
        maxdS[r] = max(maxdS[r], ds)
        if r == 3:
            q1, q2, q3 = f
            t = thr / m
            ex = 1 + (1 if q3 < t * q2 else 0) + (1 if q3 < t * q1 else 0)
            if ex != ds:
                viol_exact += 1
            bd = 1 + (1 if q3 < 2 * q2 else 0) + (1 if q3 < 2 * q1 else 0)
            if bd < ds:
                viol_bound += 1
            if q3 < 2 * q2:
                O3a2 += 1
            if q3 < 2 * q1:
                O3a1 += 1

    print(f"\n  支柱1：Omega_z 分布（C_N 上）")
    for r in range(1, 6):
        if cnt[r]:
            print(f"    Omega={r}: {cnt[r]:8d}  ({cnt[r]/nC:.6f} nC)"
                  f"   sum dS={sumdS[r]:8d}  mean={sumdS[r]/cnt[r]:6.3f}"
                  f"  max dS={maxdS[r]}")
    print(f"    Omega>=5: {cnt[5]}  （必须为 0，因 z^5 > 2N/3）")

    print(f"\n  支柱2：Omega=3 精确式违反 {viol_exact}，上界式违反 {viol_bound}")
    print(f"    #{{q3<2q2}} = {O3a2}   #{{q3<2q1}} = {O3a1}")

    UB = cnt[3] + O3a2 + O3a1 + 6 * cnt[4]
    print(f"\n  支柱3：组合账本")
    print(f"    N3={cnt[3]}  A2={O3a2}  A1={O3a1}  6*N4={6*cnt[4]}")
    print(f"    UB = {UB} = {UB/nC:.6f} nC     门槛 0.30  nC")
    print(f"    余量 = {0.30 - UB/nC:.6f} nC  ({(0.30-UB/nC)/0.30*100:.1f}%)")
    print(f"    允许的相对误差 = {(0.30*nC/UB - 1)*100:.1f}%")
    print(f"    实测 ΣA/nC = {sum(sumdS.values())/nC:.6f}"
          f"   （UB 是上界，应 >= 此值："
          f"{'是' if UB/nC >= sum(sumdS.values())/nC else '否'}）")


if __name__ == "__main__":
    for e in [int(x) for x in sys.argv[1:]] or [8]:
        run(10 ** e)
