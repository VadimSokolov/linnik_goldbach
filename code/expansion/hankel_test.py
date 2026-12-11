# Hankel criterion for exceptional zeros, and the mean square constants V_k for sums of k primes.
import mpmath as mp, json, numpy as np
from sympy import kronecker_symbol
from math import factorial
mp.mp.dps=40
def make(D):
    q=abs(D); chi=[int(kronecker_symbol(D,n)) for n in range(q)]; a=0 if D>0 else 1
    return lambda s: mp.power(q/mp.pi,s/2)*mp.gamma((s+a)/2)*mp.dirichlet(s,chi)
def sigma(D,r,K=10,N=96):
    Lam=make(D); L0=Lam(mp.mpf(1)/2); r=mp.mpf(r)
    vals=[mp.log(Lam(mp.mpf(1)/2+r*mp.expjpi(mp.mpf(2*j)/N))/L0) for j in range(N)]
    c=lambda n: mp.re(sum(vals[j]*mp.expjpi(-mp.mpf(2*j*n)/N) for j in range(N))/N)/r**n
    return [None]+[(-1)**(k+1)*k*c(2*k) for k in range(1,K+1)]
def mineig(sig,shift,n,scale):
    # matrix (sig_{i+j+shift}) scaled by scale^{2k}
    M=mp.matrix(n+1,n+1)
    for i in range(n+1):
        for j in range(n+1):
            k=i+j+shift; M[i,j]=sig[k]*scale**(2*k)
    return min(mp.eigsy(M,eigvals_only=True))
out={}
for D,r,g1 in [(-3,4,8.0397),(-4,3,6.0209),(5,3,6.6485),(-163,0.1,0.2029)]:
    sig=sigma(D,r)
    row={'true':[float(mineig(sig,3,n,g1)) for n in range(4)],'H0':[float(mineig(sig,2,n,g1)) for n in range(4)]}
    for delta in (0.45,0.3):
        fake=[None]+[sig[k]+(-1)**k*mp.mpf(delta)**(-2*k) for k in range(1,11)]
        row['fake%.2f'%delta]=[float(mineig(fake,3,n,g1)) for n in range(4)]
        row['fakeH0_%.2f'%delta]=[float(mineig(fake,2,n,g1)) for n in range(4)]
    out[D]=row; print(D,row,flush=True)
# V_k
xi=lambda s: s*(s-1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
def xil(s): return mp.diff(lambda t: mp.log(xi(t)), s)
x1=1+mp.euler/2-mp.log(4*mp.pi)/2
vals={1:x1}
for n in range(2,9): vals[n]=xil(n)
g=np.load('../gammas.npy')
V={}
for k in range(1,8):
    v=2*k*k*sum((-1)**j*vals[j+1]/(factorial(k-1-j)*factorial(k+j)) for j in range(k))
    direct=2*k*k*np.sum(np.prod([1/((j+0.5)**2+g**2) for j in range(k)],axis=0))
    V[k]=(float(v),float(direct)); print(k,mp.nstr(v,10),direct)
out['V']=V; out['xilog']={n:float(vals[n]) for n in vals}
json.dump(out,open('hankel_test.json','w'),indent=1,default=str)
