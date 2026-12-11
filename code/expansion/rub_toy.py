# Reproduce the worked table example of Rubinstein's draft (q=3,d=23,N=16)
import numpy as np, math
from sympy import primerange, legendre_symbol
from mpmath import mp, digamma, euler, mpf, zeta, log
mp.dps=30
q,d,N=3,23,16
n=N//4
H=[1,3,5,7]
def col(r):
    r%=N; return min(r,N-r)
def chi(p,m): return legendre_symbol(p%m,m) if p%m else 0
# L'/L(1,chi_d) via Hurwitz: L(s)=d^{-s} sum chi(a) zeta(s,a/d)
from mpmath import diff
from mpmath import stieltjes
L1=sum(chi(a,d)*(-digamma(mpf(a)/d)) for a in range(1,d))/d
Ld1=-log(d)*L1+sum(chi(a,d)*(-stieltjes(1,mpf(a)/d)) for a in range(1,d))/d
Lp=Ld1/L1
print('L1',L1,'Lp',Lp)
a=10**4; b=10
def run(dist_col):
    w={}
    for v in (0,1):
        for c in H: w[(v,c)]=0.05
    w[(1,dist_col)]=b
    lw=np.mean([math.log(x) for x in w.values()])
    P=0.0
    for p in primerange(3,int(a/0.05)+1):
        if p==q: continue
        lp=math.log(p); ph=p
        while ph<=a/0.05:
            co=1-chi(ph,d)
            if co:
                cell=((1+chi(ph,q))//2, col(ph))
                t=a/ph-w[cell]
                if t>0: P+=co*lp*t
            ph*=p
    M=a*(math.log(a)-1-float(euler)+float(Lp)-lw)
    return P,M
for c in H:
    P,M=run(c); print(c,round(P,3),round(M,3),round(P-M,3))
