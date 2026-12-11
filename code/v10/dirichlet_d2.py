"""D''(0) at levels alpha > 1 from the Dirichlet series:
D''(0) = -(1/8) psi''((alpha+a)/2) + sum_n chi(n) Lambda(n) (log n)^2 n^(-alpha)."""
import numpy as np, mpmath as mp
from sympy.functions.combinatorial.numbers import jacobi_symbol
N=2*10**6
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0]
def kron(D,p):
    if p==2: return 0 if D%2==0 else (1 if D%8 in (1,7) else -1)
    return int(jacobi_symbol(D%p,p))
def d2(D,alpha):
    a=1 if D<0 else 0
    arch=-float(mp.polygamma(2,(alpha+a)/2))/8
    tot=0.0
    for p in P.tolist():
        c=kron(D,p)
        if c==0: continue
        lp=np.log(p); pk=p; k=1
        while pk<=N:
            tot+=(c**k)*lp*(k*lp)**2*pk**(-alpha); pk*=p; k+=1
    return arch,tot,arch+tot
for D in (-3,-4,-7,-8,-11,-19,-23,-43,-67,-163,5,8,12,13,-15,-20,-24,21):
    print(D," ".join("%.2f: %+.4f %+.4f = %+.4f |"%((al,)+d2(D,al)) for al in (1.5,2.0)))
