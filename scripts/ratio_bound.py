import numpy as np
from scipy.integrate import quad

G = 0.5772156649015329
C2 = 2*np.exp(G)

# --- F(s): sF(s)=2e^g on [1,3]; (sF)'=F(s-1) for s>3 ---
def makeF():
    SM = 60.0; h=1e-4; n=int(SM/h)+1
    s=np.linspace(0,SM,n); W=np.zeros(n)
    for i in range(n):
        if 1e-9 < s[i] <= 3.0: W[i]=C2/s[i]
    j0=int(np.ceil(3.0/h))
    for i in range(j0,n):
        a=np.interp(s[i-1]-1.0,s,W); b=np.interp(s[i]-1.0,s,W)
        W[i]=(s[i-1]*W[i-1]+0.5*h*(a+b))/s[i]
    return s,W
def makef():
    SM=60.0; h=1e-4; n=int(SM/h)+1
    s=np.linspace(0,SM,n); W=np.zeros(n)
    for i in range(n):
        if 2.0 <= s[i] <= 4.0: W[i]=C2*np.log(s[i]-1)/s[i]
    j0=int(np.ceil(4.0/h))
    for i in range(j0,n):
        a=np.interp(s[i-1]-1.0,s,W); b=np.interp(s[i]-1.0,s,W)
        W[i]=(s[i-1]*W[i-1]+0.5*h*(a+b))/s[i]
    return s,W

s,F = makeF(); _,f = makef()
def V(A,x): return float(np.interp(x,s,A))
print("F(5)=%.4f  F(10)=%.4f  F(50)=%.4f   (F->1)" % (V(F,5),V(F,10),V(F,50)))
print("f(5)=%.4f  f(10)=%.4f  f(50)=%.4f   (f->1)" % (V(f,5),V(f,10),V(f,50)))

# --- Buchstab w_k (normalized to sum 1) ---
def buchstab(u,kmax=8,n=6001):
    ts=np.linspace(1,u,n); ws={1:1.0/ts}
    for k in range(2,kmax+1):
        prev=ws[k-1]; out=np.zeros(n)
        for i in range(n):
            t=ts[i]
            if t<=k: continue
            up=t-1.0
            if up<=1.0: continue
            vv=np.linspace(1.0,up,1200)
            out[i]=np.trapz(np.interp(vv,ts,prev),vv)/t
        ws[k]=out
    tot=sum(ws[k][-1] for k in ws)
    return {k:ws[k][-1]/tot for k in ws}, tot

w,tot = buchstab(5.0,8)
print()
print("Buchstab u=5:  w1=%.4f w2=%.4f w3=%.4f w4=%.4f  sum(w)=%.4f (=e^-g)"%(w[1],w[2],w[3],w[4],tot))
print()
print("=== 各层上界 F_k = 2e^g w_k  与  下层函数 f ===")
print("  2e^g*w1 = %.4f   (F(5)=%.4f 应接近)"%(C2*w[1],V(F,5)))
print("  2e^g*w2 = %.4f"%C2*w[2])
print("  2e^g*w3 = %.4f"%C2*w[3])
print("  2e^g*w4 = %.4f"%C2*w[4])
print()
print("=== 比值框架的界 ===")
print("  P3/|C| <= F_3(5)/f(5) = %.4f/%.4f = %.4f"%(C2*w[3],V(f,5),C2*w[3]/V(f,5)))
print("  P3/|C| <= F_3(5)/omega_e(5) = %.4f/%.4f = %.4f  (omega_e = e^g * omega = 真值归一)"%(C2*w[3],1.0,C2*w[3]))
print("  真值 w3/sum(w) = %.4f   门槛 0.30"%w[3])
print("  纯绝对计数路线需要 2e^g*w3 = %.4f <= 0.30 -> %s"%(C2*w[3], "成立" if C2*w[3]<=0.30 else "不成立"))
print("  比值路线需要 0.533 <= 0.30 -> 差 %.2f 倍"%(C2*w[3]/V(f,5)/0.30))
