import numpy as np, sys, json, time
from math import gcd, log
from collections import defaultdict
from sympy import factorint, primerange
from sympy.ntheory import n_order
sys.setrecursionlimit(10000)
def orders_upto(P):
    d=defaultdict(float)  # e -> log F_e
    for p in primerange(3,P):
        e=n_order(2,p); d[e]+=log((p-1)/(p-2))
    return d
def build(P,Efull):
    d=orders_upto(P)
    # full factorization of 2^e-1 for e<=Efull: add primes > P with order e
    for e in range(2,Efull+1):
        for q in factorint(2**e-1):
            if q>=P and n_order(2,q)==e: d[e]+=log((q-1)/(q-2))
    es=sorted(d); a=np.array([np.expm1(d[e]) for e in es]); return es,a
def fbar(es,a,thr):
    n=len(es); ratio=a/np.array(es,float)
    suf=np.maximum.accumulate(ratio[::-1])[::-1]
    tot=1.0; nodes=0
    stack=[(0,1.0,1)]
    while stack:
        i,prod,L=stack.pop()
        for j in range(i,n):
            if prod*suf[j]<thr: break
            e=es[j]; LL=L//gcd(L,e)*e; t=prod*a[j]/LL
            if t<thr: continue
            tot+=t; nodes+=1
            stack.append((j+1,prod*a[j],LL))
    return tot,nodes
if __name__=='__main__':
  out={}
  for P in (10**5,10**6,10**7):
      t0=time.time(); es,a=build(P,80); 
      for thr in (1e-9,1e-10,1e-11):
          v,nodes=fbar(es,a,thr); out['%d_%g'%(P,thr)]=(v,nodes)
          print(P,thr,'%.9f'%v,nodes,'%.0fs'%(time.time()-t0),flush=True)
  json.dump(out,open('romanoff_fbar2.json','w'),indent=1)
