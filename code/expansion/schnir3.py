import numpy as np, json
from scipy.signal import fftconvolve
X=10**7
s=np.ones(X+1,bool); s[:2]=False
for p in range(2,int(X**.5)+1):
    if s[p]: s[p*p::p]=False
P=s.astype(float); r=np.rint(fftconvolve(P,P)[:X+1])
C2=0.6601618158468696; Sg=np.full(X+1,2*C2)
for p in np.nonzero(s)[0]:
    if p>2: Sg[::p]*=(p-1)/(p-2)
out={}
for lo,hi in [(4,X),(X//2,X),(9*X//10,X)]:
    ev=np.arange(lo+(lo%2),hi+1,2); re=r[ev]; S=Sg[ev]
    plain=re.sum()**2/(len(ev)*(re**2).sum())
    w=1/S; weighted=(re*w).sum()**2/(len(ev)*((re*w)**2).sum())
    # also divide by smooth size
    ln=np.log(ev); w2=1/(S*ev/ln**2); full=(re*w2).sum()**2/(len(ev)*((re*w2)**2).sum())
    out['%d_%d'%(lo,hi)]={'plain':plain,'weight 1/S':weighted,'weight 1/(S n/log^2 n)':full,'true':float((re>0).mean())}
    print(lo,hi,out['%d_%d'%(lo,hi)])
json.dump(out,open('schnir3.json','w'),indent=1)
