"""Partial sums of R0 = sum over odd squarefree d of f(d)/ord_d(2), f(p)=1/(p-2)."""
import numpy as np, sys
from math import gcd
from sympy import n_order
D=int(sys.argv[1])
spf=np.zeros(D+1,dtype=np.int64)
for p in range(2,int(D**0.5)+1):
    if spf[p]==0:
        v=spf[p*p::p]; v[v==0]=p
spf[spf==0]=np.arange(D+1)[spf==0]
spf=spf.tolist()
od={}
tot=1.0; lo=1.0; hi=0.0; cps=[10**5,3*10**5,10**6,3*10**6,10**7]; out=[]
for d in range(3,D+1,2):
    m=d; f=1.0; L=1; ok=True
    while m>1:
        p=spf[m]; m//=p
        if m%p==0: ok=False;break
        o=od.get(p)
        if o is None: o=od[p]=n_order(2,p)
        L=L*o//gcd(L,o); f/=(p-2)
    if ok:
        tot+=f/L
        if L<=140: lo+=f/L
        else: hi+=f/L
    if d+1 in cps or d+2 in cps or d==D or d==D-1: out.append((d,tot))
for d,t in out: print(d, f"{t:.8f}")
print("order<=140 part", f"{lo:.10f}", "order>140 part", f"{hi:.10f}", "combined lower bound", f"{1.9299359356+hi:.8f}")
