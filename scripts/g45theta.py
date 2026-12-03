import math
# theta-allocation integral over the sorted region of the P3 volume
# region: u1=1/5+a, u2=1/5+b, u3=3/5-a-b ;  0 <= a <= b ;  a+2b <= 2/5
# measure: du1 du2 du3 / (u1 u2 u3)  restricted to sum=1  ->  da db /(u1 u2 u3)
g = 0.5772156649015329
e = math.exp(g)
A = 2.0 * e
J3 = 0.4060577282
J2 = math.log(4.0)
J4 = 0.0147212000
S = 1.0 + J2 + J3 + J4
P3 = J3 / S


def F(s):
    # upper linear-sieve function, G(u)=2e^g ln u on 1<=u<=3
    if s >= 3.0:
        return 1.248612          # F(5) computed by ODE
    return A / s


def integ(c, M=3000):
    """<F(5*c*u3)> over the sorted region; also returns region measure."""
    h = 0.2 / M
    tot = num = 0.0
    for i in range(M):
        a = (i + 0.5) * h
        bmin = a
        bmax = min(0.4 - a, (0.4 - a) / 2.0)
        if bmax <= bmin:
            continue
        Nb = max(1, int(round((bmax - bmin) / h)))
        hb = (bmax - bmin) / Nb
        for j in range(Nb):
            b = bmin + (j + 0.5) * hb
            u3 = 0.6 - a - b
            w = 1.0 / ((0.2 + a) * (0.2 + b) * u3)
            tot += w * h * hb
            num += w * F(5.0 * c * u3) * h * hb
    return num / tot, tot


if __name__ == '__main__':
    _, tot = integ(1.0)
    print('sorted-region measure = %.6f   (should be J3 = %.6f)' % (tot, J3))
    print('P3 = %.8f   F(5/2) = %.6f' % (P3, F(2.5)))
    print()
    for c, lab in [(0.0, 'uniform theta=1/2'), (1.0, 'theta=u3'),
                   (0.5, 'theta=u3/2'), (4.0 / 7, 'theta=(4/7)u3'),
                   (0.686868, 'theta=0.3435 uniform')]:
        if c == 0.0:
            v = F(2.5)
        elif c == 0.686868:
            v = F(5 * 0.343436)
        else:
            v, _ = integ(c)
        b = P3 * v
        print('%-22s <F>=%.6f  P3<F>=%.6f  margin=%.4f' % (lab, v, b, 0.30 / b))
