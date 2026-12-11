import numpy as np, sys, json
from math import gcd
from sympy import n_order, primerange
sys.setrecursionlimit(100000)
def run(P,thr):
    ps=[p for p in primerange(3,P)]
    ords=[n_order(2,p) for p in ps]
    # sort by g/ord contribution? keep increasing p
    tot=1.0  # m=1
    cnt=0
    def dfs(i,g,L):
        nonlocal tot,cnt
        for j in range(i,len(ps)):
            gg=g/(ps[j]-2)
            if gg < thr*1e-3 : break          # g only decreases with larger p (since sorted)
            o=ords[j]; LL=L//gcd(L,o)*o
            term=gg/LL
            if term<thr: 
                continue
            tot+=term; cnt+=1
            dfs(j+1,gg,LL)
    dfs(0,1.0,1)
    return tot,cnt
out={}
for P in (10**4,10**5,10**6):
    for thr in (1e-9,1e-11):
        t,c=run(P,thr); out['%d_%g'%(P,thr)]=(t,c); print(P,thr,t,c,flush=True)
json.dump(out,open('romanoff_fbar.json','w'),indent=1)
