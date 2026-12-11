# Independent check of the passage from (M) to the residue sum ([R] v2, Part II, section 5) on the small example
# q = 11, d = 1319, N = 16, T = T2 = {[1]}, m = 1, b = 10, a = 10000, weights 10 (distinguished) and 0.05.
import numpy as np, mpmath as mp, json
mp.mp.dps=25
q,d,Nmod=11,1319,16; a=10000.0; b=10.0; wsmall=0.05; Y=200000
def leg(r,p): 
    r%=p
    return 0 if r==0 else (1 if pow(r,(p-1)//2,p)==1 else -1)
sieve=np.ones(Y+1,bool); sieve[:2]=False
for p in range(2,int(Y**.5)+1):
    if sieve[p]: sieve[p*p::p]=False
primes=[int(p) for p in np.nonzero(sieve)[0]]
cols=[1,3,5,7]
def col(r):
    r%=16; return min(r,16-r)
# list of (r, coefficient, row, column) and of all prime powers with the family weight
terms=[]
for p in primes:
    if p==2 or p==q: continue
    r=p
    while r<=Y:
        c=(1-leg(r,d))*np.log(p)
        if c!=0: terms.append((r,c,(1+leg(r,q))//2,col(r)))
        r*=p
def mul(u,s):  # product in H
    return col(u*s)
def P(u):
    tot=0.0
    for r,c,v,s in terms:
        w=b if (v==1 and s==mul(u,1)) else wsmall
        tot+=c*max(a/r-w,0.0)
    return tot
# c_chi = L'/L(1,chi) by Stieltjes constants of the Hurwitz zeta function
def cchi(mod,chi):
    s0=mp.mpf(0); s1=mp.mpf(0)
    for k in range(1,mod):
        x=chi(k)
        if x==0: continue
        al=mp.mpf(k)/mod
        s0+=x*(-mp.digamma(al)); s1+=x*mp.stieltjes(1,al)
    return float(-s1/s0-mp.log(mod))
cd=cchi(d,lambda k: leg(k,d)); cq=cchi(q,lambda k: leg(k,q))
g=float(mp.euler)
meanlogw=(np.log(10)+7*np.log(0.05))/8
M=a*(np.log(a)-1-g+cd-meanlogw)
Ps={u:P(u) for u in cols}
ex={u:Ps[u]-M for u in cols}
# residue sum at y = a/b = 1000, directly from primes and from the cells
y=a/b
Sqd=sum(c*(1+leg(r,q))*(y/r-1) for r,c,v,s in terms if r<=y)
# eta = chi_q chi_d: c_eta
ceta=cchi(q*d,lambda k: leg(k,q)*leg(k,d))
Rqd=Sqd-y*np.log(y)+(1+g+cq-cd-ceta)*y
out=dict(c_chi_d=cd,c_chi_q=cq,c_eta=ceta,M=M,P=Ps,excess=ex,mean_excess=float(np.mean(list(ex.values()))),
         S_qd_1000=Sqd,R_qd_1000=Rqd,distinguished_part=(b/8)*Rqd*1.0)
print(json.dumps(out,indent=1)); json.dump(out,open('code/link4_check.json','w'),indent=1)
