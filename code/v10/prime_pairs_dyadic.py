# usage: python3 prime_pairs_dyadic.py n
# Tests the Hardy and Littlewood prime pair formula on shifts h that are
# differences of sums of k powers of 2 (k = 1, 2), the only shifts that enter
# the integral of |S|^2 |G|^(2k).  psi2(h) = sum Lambda(m) Lambda(m+h), m+h <= N.
import sys, numpy as np
from math import log, sqrt
from sympy import factorint
n=int(sys.argv[1]); N=2**n; L=n
sieve=np.ones(N+1,dtype=bool); sieve[:2]=False
for i in range(2,int(N**0.5)+1):
    if sieve[i]: sieve[i*i::i]=False
pr=np.nonzero(sieve)[0]
a=np.zeros(2*N); a[pr]=np.log(pr)
for p in pr[pr<=int(N**0.5)+1]:
    q=int(p)*int(p)
    while q<=N: a[q]=log(p); q*=int(p)
f=np.fft.rfft(a); ac=np.fft.irfft(f*np.conj(f),2*N); del f
C2=0.6601618158
def sing(h):
    o=h
    while o%2==0: o//=2
    s=2*C2
    for p in factorint(o): s*=(p-1)/(p-2)
    return s
def stats(hs,label):
    r=[];e=[]
    for h in hs:
        m=sing(h)*(N-h); v=ac[h]; r.append(v/m); e.append((v-m))
    r=np.array(r); e=np.array(e)
    print(f"{label}: shifts {len(hs)}, mean ratio {r.mean():.5f}, max |ratio-1| {abs(r-1).max():.5f}, "
          f"rms error = N^{log(sqrt((e**2).mean()))/log(N):.3f}, max error = N^{log(abs(e).max())/log(N):.3f}")
    return r,e
print(f"N=2^{n}")
D1=sorted({2**v-2**u for v in range(1,L) for u in range(1,v)})
r,e=stats(D1,"k=1")
for d in (1,2,3,4,6,8,10,12):
    h=2**(d+1)-2
    print(f"  h=2^{d+1}-2: S(h)={sing(h):.4f} ratio={ac[h]/(sing(h)*(N-h)):.5f} error/sqrt(N)={(ac[h]-sing(h)*(N-h))/sqrt(N):.1f}")
pw=[2**v for v in range(1,L-1)]
D2=sorted({abs(x+y-z-w) for x in pw for y in pw for z in pw for w in pw} - {0})
D2=[h for h in D2 if h<=N//2]
stats(D2,"k=2 (h <= N/2)")
rng=np.random.default_rng(1); R=sorted(set((2*rng.integers(1,N//4,size=3000)).tolist()))
stats(R,"random even h <= N/2")
