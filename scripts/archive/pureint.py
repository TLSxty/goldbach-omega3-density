"""关键计算：如果"P3 恰好 = 全部满足 q1>y, m 粗糙的 Omega=3 整数"这个纯整数计数，
   那么 P3 的精确上界是多少？——这是比值框架能不能用的判据。

思路：把 P3 拆成"纯整数事件"与"p 素数"的乘积：
   P3/|C| = [ Omega=3 且 m 粗糙 的 m 占比 ] × [ 但 m 必须落在 N-C 三点上 ]

由于 C 的定义是"p 素数 + m 粗糙"，即：
   |C| = #{p 素数, p in (N/3,2N/3)} × [给定 p 时 m 粗糙的概率]
   P3  = #{p 素数, m = N-p 粗糙且 Omega(m)=3}

所以比值 P3/|C| 就是条件概率：
   P( Omega(m)=3 | m 粗糙, m = N-p 且 p 素数 )

关键观察：条件 "p 素数" 对 m 的因子结构【没有直接约束】，
但 m = N-p 与 p 的关联通过"m mod 小素数"体现。

因此纯整数模型：
   P3/|C| = #{m ~ N/3..2N/3 : m 粗糙, Omega(m)=3, N-m 素数超筛} /
            #{m : m 粗糙, N-m 素数超筛}
"""
import numpy as np, math

N = 10**8
hi = (2*N)//3 + 2
spf = np.zeros(hi+1, dtype=np.int32)
for i in range(2, int(hi**0.5)+1):
    if spf[i] == 0:
        sl = spf[i*i::i]
        sl[sl == 0] = i
idx = np.arange(hi+1, dtype=np.int32)
m0 = (spf == 0)
m0[0] = False; m0[1] = False
spf[m0] = idx[m0]
is_p = (spf == idx)

lo = N//3 + 1
hii = (2*N)//3
LN = math.log(N)
y = N**0.2


def fac(n):
    o = []
    while n > 1:
        q = int(spf[n]); o.append(q); n //= q
    return o


# 对 m 直接枚举（不是对 p）
cnt_rough = 0
om_cnt = {}
for m in range(lo, hii+1):
    f = fac(m)
    if f[0]**5 <= N:
        continue
    cnt_rough += 1
    om_cnt[len(f)] = om_cnt.get(len(f), 0) + 1

print("区间 (N/3,2N/3] 内 N^{1/5}-粗糙整数 m 的个数 =", cnt_rough)
tot = float(cnt_rough)
print("纯整数模型 Omega 分布：")
for k in sorted(om_cnt):
    print("  Omega=%d  %.4f" % (k, om_cnt[k]/tot)
          if False else "  Omega=%d  %.4f" % (k, om_cnt[k]/tot))
print()
print("对照 |C| 上的实测分布：P1=0.3773 P2=0.4925 P3=0.1263 P4=0.0039")
