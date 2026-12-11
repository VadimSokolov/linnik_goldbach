"""Problem 4.5: for each level alpha > 1, the least y such that 'every prime <= y inert' forces D''(0) < 0.
D''(0) <= arch(alpha) + sum_{p<=y} I(p) + sum_{p>y} S(p), exponents alpha; tail beyond 1e7 bounded by an integral."""
import numpy as np, mpmath as mp
N=10**7
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0].astype(float); lp=np.log(P)
def run(alpha):
    I=np.zeros_like(P); S=np.zeros_like(P)
    for k in range(1,60):
        t=lp*(k*lp)**2*P**(-alpha*k)
        S+=t; I+=(-1)**k*t
    # tail of sum_{n>N} Lambda(n) log^2 n n^-alpha <= 1.04 * int_N^inf log^2 u u^-alpha du
    a1=alpha-1; LN=np.log(N)
    tail=1.04*N**(-a1)*(LN**2/a1+2*LN/a1**2+2/a1**3)
    tailS=S.sum()-np.cumsum(S)+tail; cumI=np.cumsum(I)
    out=[]
    for par,a in (('odd',1),('even',0)):
        arch=-float(mp.polygamma(2,(alpha+a)/2))/8
        ub=arch+cumI+tailS
        j=int(np.argmax(ub<0)) if (ub<0).any() else -1
        out.append((par,arch,int(P[j]) if j>=0 else None))
    return out,tail
for al in (1.25,1.5,2.0,3.0,4.0):
    o,t=run(al); print("alpha=%.2f tail<=%.1e  "%(al,t)+"  ".join("%s: arch=%.4f y=%s"%x for x in o))
