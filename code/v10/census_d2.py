"""Census: D''(0) at level 2 for every fundamental discriminant |D| <= DMAX.
D''(0) = -(1/8) psi''((2+a)/2) + sum chi(n) Lambda(n) log^2 n / n^2, primes up to 1e6 (tail < 2.2e-4)."""
import numpy as np, sys, csv
from sympy.functions.combinatorial.numbers import jacobi_symbol
from sympy import factorint
DMAX=int(sys.argv[1]) if len(sys.argv)>1 else 2000
N=10**6
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
P=np.nonzero(s)[0]; lp=np.log(P.astype(float))
K=12
T=[lp*(k*lp)**2*P.astype(float)**(-2.0*k) for k in range(1,K+1)]
S_odd=sum(T[k] for k in range(0,K,2)); S_even=sum(T[k] for k in range(1,K,2))
def is_fund(D):
    if D%4==1:
        return all(e==1 for e in factorint(abs(D)).values())
    if D%4==0:
        m=D//4
        return m%4 in (2,3) and all(e==1 for e in factorint(abs(m)).values())
    return False
def kron_table(D):
    q=abs(D); t=np.zeros(q,dtype=np.int8)
    for n in range(1,q):
        m=n; r=1; e=0
        while m%2==0: m//=2; e+=1
        if e:
            if D%2==0: t[n]=0; continue
            if e%2 and D%8 in (3,5): r=-r
        t[n]=r*(int(jacobi_symbol(D%m,m)) if m>1 else 1)
    return t
ARCH={1:0.103599580529,0:0.300514225790}
rows=[]
for D in list(range(-3,-DMAX-1,-1))+list(range(5,DMAX+1)):
    if not is_fund(D): continue
    tab=kron_table(D); c=tab[P%abs(D)].astype(float)
    a=1 if D<0 else 0
    val=ARCH[a]+np.sum(c*S_odd)+np.sum(c*c*S_even)
    # least prime with chi(p) != -1
    j=int(np.argmax(c!=-1)); rows.append((D,val,int(P[j])))
with open('../data/census_d2.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['D','D2_at_level_2','least_prime_not_inert'])
    for r in rows: w.writerow([r[0],f"{r[1]:.5f}",r[2]])
R=np.array([(r[0],r[1],r[2]) for r in rows])
for name,m in (('odd (D<0)',R[:,0]<0),('even (D>0)',R[:,0]>0)):
    sub=R[m]; neg=sub[sub[:,1]<0]
    print(name,'count',len(sub),'negative',len(neg),'share %.3f'%(len(neg)/len(sub)))
    for lo,hi in ((0,100),(100,500),(500,1000),(1000,DMAX)):
        ss=sub[(abs(sub[:,0])>lo)&(abs(sub[:,0])<=hi)]
        if len(ss): print('   |D| in (%d,%d]: %d of %d negative'%(lo,hi,(ss[:,1]<0).sum(),len(ss)))
    print('   first negatives:',[int(x) for x in neg[:12,0]])
    print('   most negative:',sorted([(round(float(v),3),int(d)) for d,v,_ in sub])[:5])
    # by least non-inert prime
    for q in (2,3,5,7,11,13):
        ss=sub[sub[:,2]==q]
        if len(ss): print('   least non inert prime %d: %d of %d negative'%(q,(ss[:,1]<0).sum(),len(ss)))
