"""渐近版本的 frac(theta) 与最优 theta。

连续测度（J_k 的极限）：排序 u1<=u2<=u3, u_i>=1/5, sum u_i = 1，
  密度 du1 du2 / (u1 u2 u3)
参数化  u1 = 0.2 + a,  u2 = 0.2 + b,  u3 = 0.6 - a - b
区域   0 <= a <= b,  a + 2b <= 0.4
权重   w = 1/((0.2+a)(0.2+b)(0.6-a-b))

短区间区： u1+u2 > 1 - theta   <=>   a + b > 0.8 - theta

引理（严格）：u1<=u2<=u3 且 sum=1  ==>  u1+u2 = 1-u3 <= 2/3。
   故 theta <= 1/3 时短区间区为空。

界： T/|C| <= P3 * [ frac/V1 + (1-frac)*F(5*theta) ]
此处 V1 取实测值（它是 N 的函数，但只有对数级别的漂移）。
"""
import sys
import numpy as np

EULER = 0.5772156649015329
TWO_EG = 2 * np.exp(EULER)
P3 = 0.144657013684
TARGET = 0.30


def F_of(u):
    """线性筛上界函数（u<=3 解析；3<u<=5 用递推积分）。"""
    if u <= 3.0:
        return TWO_EG / u
    if u <= 5.0:
        # (tF(t))' = F(t-1)；3<=t<=4 时 F(t-1)=2e^g/(t-1)
        # tF(t) = 4F(4) + int_4^t 2e^g/(s-1) ds = 2e^g(1+ln(3/2)) + 2e^g ln((t-1)/3)
        return (TWO_EG * (1 + np.log(1.5) + np.log((u - 1) / 3.0))) / u
    raise ValueError


def measure(theta, M=2000):
    """返回 (frac, total) —— 归一化后的短区间质量。"""
    tot = 0.0
    frac = 0.0
    h = 0.4 / M
    for i in range(M + 1):
        a = i * h
        if a > 0.4 / 3.0:
            break
        bmax = min((0.4 - a) / 2.0, 1.0)
        bmin = a
        if bmin > bmax:
            continue
        n = max(int((bmax - bmin) / h), 1)
        hb = (bmax - bmin) / n
        for j in range(n + 1):
            b = bmin + j * hb
            w = 1.0 / ((0.2 + a) * (0.2 + b) * (0.6 - a - b))
            wt = h * hb * w
            if j == 0 or j == n:
                wt *= 0.5
            if i == 0 or a + h > 0.4 / 3.0:
                wt *= 0.5
            tot += wt
            # u1 = 0.2+a, u2 = 0.2+b  =>  u1+u2 = 0.4+a+b
            # 短区间条件 u1+u2 > 1-theta  <=>  a+b > 0.6-theta
            if a + b > 0.6 - theta:
                frac += wt
    return frac / tot, tot


def main():
    V1 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.276   # 1e8 附近的值
    print('V1 = %.4f   P3 = %.6f   目标 %.2f' % (V1, P3, TARGET))
    print()
    print(' theta   frac(短区间)  F(5t)    frac/V1   (1-frac)F   bracket   bound/|C|  余量   判定')
    print(' ' + '-' * 92)
    best = None
    for i in range(0, 41):
        th = 0.28 + 0.01 * i
        fr, tot = measure(th)
        F = F_of(5 * th) if 5 * th <= 5 else float('nan')
        br = fr / V1 + (1 - fr) * F
        b = P3 * br
        ok = 'PASS' if b < TARGET else 'FAIL'
        print(' %.3f   %.6f     %.5f   %.4f    %.5f     %.5f   %.6f  %.4f  %s'
              % (th, fr, F, fr / V1, (1 - fr) * F, br, b, TARGET / b, ok))
        if best is None or b < best[0]:
            best = (b, th)
    print()
    print(' 最优 theta = %.3f   bound = %.6f   余量 = %.4f' % (best[1], best[0], TARGET / best[0]))
    print(' 对照：theta=1/3 (短区间为空) bound = %.6f 余量 %.4f'
          % (P3 * F_of(5.0 / 3.0), TARGET / (P3 * F_of(5.0 / 3.0))))
    print(' 对照：theta=1/2 (旧版)      bound = %.6f 余量 %.4f'
          % (P3 * F_of(2.5), TARGET / (P3 * F_of(2.5))))


if __name__ == '__main__':
    main()
