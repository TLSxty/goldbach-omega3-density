# 关键结构验证：r5 求和里出现的全部模数 Q 是否都是"光滑模数"？
# Q = a*b，a,b 为 N-p 的最小两个素因子（含重数），a>=b?
# 结论预期：Q 是 N^0.4-光滑的（P+(Q) <= N^0.4）
import numpy as np, math
from sympy import primerange

N = 10**8
lo = N // 3 + 1
hi = 2 * N // 3
z = int(round(N ** 0.2))
sieve = np.ones(hi + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(hi ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i:: i] = False
P = np.nonzero(sieve)[0]
seg = P[(P > lo) & (P < hi)]
small = list(primerange(2, z + 1))
m = N - seg
ok = np.ones(seg.size, dtype=bool)
for q in small:
    ok &= (m % q != 0)
Cm = (N - seg[ok]).astype(np.int64)
print("|C| =", Cm.size)

def factor(mv):
    f = []; x = mv; q = 2
    while q * q <= x and q <= 10 ** 7:
        if x % q == 0:
            e = 0
            while x % q == 0:
                x //= q; e += 1
            f.append((q, e))
        q = 3 if q == 2 else q + 2
    if x > 1: f.append((x, 1))
    return f

Qset = {}
maxPplus = 0
maxQ = 0
ntot = 0
for i in range(Cm.size):
    mv = int(Cm[i])
    pr = []
    for (q, e) in factor(mv): pr.extend([q] * e)
    pr.sort()
    for i1 in range(len(pr)):
        a = pr[i1]
        if a <= z: continue
        for i2 in range(i1 + 1, len(pr)):
            b = pr[i2]
            if a * b * b >= mv: break
            Q = a * b
            Qset[Q] = (a, b)
            maxPplus = max(maxPplus, b)
            maxQ = max(maxQ, Q)
            ntot += 1
print("distinct Q:", len(Qset), "pairs:", ntot)
print("max Q = %d  (theta=%.4f)" % (maxQ, math.log(maxQ)/math.log(N)))
print("max P+(Q) = %d  (theta=%.4f)" % (maxPplus, math.log(maxPplus)/math.log(N)))
print("all P+(Q) <= N^0.4 ?", maxPplus <= N ** 0.4)
# a 的范围
al = [v[0] for v in Qset.values()]; bl = [v[1] for v in Qset.values()]
print("a in [%d, %d]  theta_a in [%.4f, %.4f]" % (min(al), max(al), math.log(min(al))/math.log(N), math.log(max(al))/math.log(N)))
print("b in [%d, %d]  theta_b in [%.4f, %.4f]" % (min(bl), max(bl), math.log(min(bl))/math.log(N), math.log(max(bl))/math.log(N)))
# Q 的 omega（不同素因子数）分布
from collections import Counter
c = Counter(len(set(v)) for v in Qset.values())
print("omega(Q) dist:", dict(c))
# 分档：Q 的光滑度
for t in [0.30, 0.35, 0.40]:
    n = sum(1 for v in Qset.values() if v[1] <= N ** t)
    print("P+(Q) <= N^%.2f : %d / %d" % (t, n, len(Qset)))
