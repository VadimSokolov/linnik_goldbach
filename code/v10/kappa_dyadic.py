# usage: python3 kappa_dyadic.py n
# kappa_N = sum over 1 <= mu < nu <= L of psi2(N; 2^nu - 2^mu) divided by the
# Hardy and Littlewood prediction sum S(h)(N - h).  The sieve gives kappa <= C1/2.
import sys, numpy as np
from math import log
from sympy import factorint
n=int(sys.argv[1]); N=2**n; L=n
sieve=np.ones(N+1,dtype=bool); sieve[:2]=False
for i in range(2,int(N**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]
a=np.zeros(2*N); a[pr]=np.log(pr)
f=np.fft.rfft(a); ac=np.fft.irfft(f*np.conj(f),2*N)
C2=0.6601618158
def sing(d):
    s=2*C2
    for p in factorint(2**d-1): s*=(p-1)/(p-2)
    return s
num=den=0.0; sav=0.0; cnt=0
for nu in range(1,L+1):
    for mu in range(1,nu):
        h=2**nu-2**mu
        if h>=N: continue
        num+=ac[h]; den+=sing(nu-mu)*(N-h); sav+=sing(nu-mu); cnt+=1
print(f"N=2^{n}: pairs {cnt}, kappa = {num/den:.5f}, mean singular series {sav/cnt:.4f} (limit 2*C0*R0/... = {2*0.6601618*1.93656:.4f})")
