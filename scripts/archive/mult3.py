import numpy as np, math
N = 10**8
hi = (2*N)//3 + 2
spf = np.zeros(hi+1, dtype=np.int32)
for i in range(2, int(hi**0.5)+1):
    if spf[i]==0:
        sl=spf[i*i::i]; sl[sl==0]=i
idx=np.arange(hi+1,dtype=np.int32)
m0=(spf==0); m0[0]=False; m0[1]=False; spf[m0]=idx[m0]
is_p=(spf==idx)
z=N**0.2
lo=N//3+1; hii=(2*N)//3
plist=np.nonzero(is_p[lo:hii+1])[0]+lo
def factor(n):
    out=[]
    while n>1:
        q=int(spf[n]); out.append(q); n//=q
    return out
fs=[]
for p in plist:
    m=N-int(p)
    if int(spf[m])>z: fs.append(factor(m))
n=len(fs); print("|C| =", n)
f3=[f for f in fs if len(f)==3]
print("Omega=3:", len(f3), "share %.4f"%(len(f3)/n))

LN=math.log(N)
print()
print("== Omega=3: distribution of the LARGEST pair q2*q3 = m/q1 ==")
e=[math.log(f[1]*f[2])/LN for f in f3]
e=np.array(e)
for t in [0.55,0.60,0.65,0.6667,0.70,0.75,0.80]:
    frac=(e<=t).mean()
    print("  q2*q3 <= N^%.4f : %6.4f   (share of |C| = %6.4f)"%(t,frac,frac*len(f3)/n))
print("  max exp = %.4f  min exp = %.4f"%(e.max(), e.min()))

print()
print("== bound  P3 <= U(theta)/3 + #{q2q3 > N^theta} (last term NOT bounded) ==")
print("%-8s %-10s %-10s"%("theta","U/3","R'"))
appr=[0.50,0.55,0.5714,0.60,0.6667]
pairs=[]
for f in f3:
    a,b,c=f[0],f[1],f[2]
    pairs.append((a*b,a*c,b*c))
for t in appr:
    lim=N**t
    U=0
    for tr in pairs:
        for pr in tr:
            U += 1 if pr<=lim else 0
    rp=sum(1 for tr in pairs if tr[2]>lim)
    print("%-8.4f %-10.4f %-10.4f   U=%.4f"%(t, U/n/3, rp/n, U/n))
