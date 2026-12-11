"""If chi(p) = -1 for every prime p <= y, how small can D''(0) at level 2 be forced?
I(p) = sum_k (-1)^k log p (k log p)^2 p^(-2k) (inert), S(p) = sum_k log p (k log p)^2 p^(-2k) (split).
Best case for positivity: every prime above y splits.  D''(0) <= arch + sum_{p<=y} I(p) + sum_{p>y} S(p)."""
import numpy as np
N=10**7
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0].astype(float); lp=np.log(P)
I=np.zeros_like(P); S=np.zeros_like(P)
for k in range(1,30):
    t=lp*(k*lp)**2*P**(-2.0*k)
    S+=t; I+=(-1)**k*t
tailS=S.sum()-np.cumsum(S)            # sum over primes > p (up to N); remainder beyond N is < 3e-5
cumI=np.cumsum(I)
print("total split sum, all primes up to 1e7:",S.sum())
for arch,name in ((0.103597,'odd'),(0.300514,'even')):
    for j in range(12):
        ub=arch+cumI[j]+tailS[j]+3e-5
        print(name,"all primes <= %d inert: D''(0) <= %+.4f"%(int(P[j]),ub))
