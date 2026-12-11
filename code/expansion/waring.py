# Schnirelmann density and Cauchy-Schwarz for sums of k-th powers and of primes
import numpy as np, json
from scipy.signal import fftconvolve
from math import gamma, log, ceil
out={}
def conv(a,b,X): return np.rint(fftconvolve(a,b)[:X+1])
def schnir(ind):  # inf_{n>=1} A(n)/n, A counts 1..n
    c=np.cumsum(ind[1:]); n=np.arange(1,len(ind)); r=c/n; i=r.argmin(); return float(r[i]),int(n[i])
def hbound(sig):
    # sigma(hA)>=1-(1-sig)^h ; need >=1/2 then two copies of hA cover N (Schnirelmann/Mann)
    if sig>=1: return 1
    h=ceil(log(0.5)/log(1-sig)); return 2*h
for k,X,ss in [(2,10**6,[2,3,4]),(3,10**6,[3,4,5,6,7,8,9]),(4,10**6,[4,6,8,10,12,16,19])]:
    pw=np.zeros(X+1); m=0
    while m**k<=X: pw[m**k]+=1; m+=1
    r=pw.copy(); I=pw.copy(); rows=[]
    for s in range(2,max(ss)+1):
        r=fftconvolve(r,pw)[:X+1]
        I=(fftconvolve(I,pw)[:X+1]>0.5).astype(float)
        if s in ss:
            ind=I
            sig,at=schnir(ind)
            cs=(r[1:].sum())**2/((r[1:]**2).sum())/X
            dens=ind[1:].mean()
            mean_pred=gamma(1+1/k)**s/gamma(1+s/k)*X**(s/k)
            rows.append({'s':s,'density_to_X':dens,'CS_lower':cs,'schnirelmann':sig,'attained_at':at,
                         'missing_count':int(X-ind[1:].sum()),'largest_missing':int(np.nonzero(ind==0)[0].max()) if (ind==0).any() else 0,
                         'sum_r/pred':float(r.sum()/mean_pred),'summand_bound':s*hbound(sig) if sig>0 else None})
            print(k,rows[-1])
    out['k=%d'%k]=rows
# primes, Schnirelmann's theorem
X=10**7
s=np.ones(X+1,bool); s[:2]=False
for p in range(2,int(X**.5)+1):
    if s[p]: s[p*p::p]=False
P=s.astype(float)
r=conv(P,P,X)
A=(r>0).astype(float); A[0]=1; A[1]=1
sig,at=schnir(A)
even=np.arange(X+1)%2==0
cs=(r[1:].sum())**2/((r[1:]**2).sum())/X
out['primes']={'X':X,'schnirelmann_{0,1}+P+P':sig,'at':at,'CS_density_P+P':cs,'true_density_P+P':float((r[1:]>0).mean()),
  'sumr2/(X^3/log^4 X)':float((r**2).sum()/(X**3/np.log(X)**4))}
print(out['primes'])
json.dump(out,open('waring.json','w'),indent=1)
