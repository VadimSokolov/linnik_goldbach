"""Data for Chapter 3: how far the true least primes sit below the bounds that are now unconditional.
(1) P(q) = max over a of the least prime = a mod q, q <= QMAX, against (phi(q) log q)^2 and phi(q) log^2 q.
(2) Least quadratic nonresidue n_p and least primitive root g(p) for primes p <= PMAX:
    record values, against log^2 p (GRH bounds) and log p log log p (conjectured size of records)."""
import numpy as np, sys, math, csv
QMAX=int(sys.argv[1]); PMAX=int(sys.argv[2])
# sieve
N=max(PMAX, 40*QMAX*QMAX)+1
s=np.ones(N+1,dtype=bool); s[:2]=False
for i in range(2,int(N**0.5)+1):
    if s[i]: s[i*i::i]=False
primes=np.nonzero(s)[0]
def phi(n):
    r=n; m=n; p=2
    while p*p<=m:
        if m%p==0:
            while m%p==0: m//=p
            r-=r//p
        p+=1
    if m>1: r-=r//m
    return r
rows=[]
for q in range(3,QMAX+1):
    need=set(a for a in range(1,q) if math.gcd(a,q)==1); worst=0
    for p in primes:
        if p<=q and q%p==0: continue
        r=int(p%q)
        if r in need:
            need.discard(r); worst=int(p)
            if not need: break
    if need: raise SystemExit(f"sieve too short at q={q}")
    f=phi(q); L=math.log(q)
    rows.append((q,f,worst,worst/(f*L)**2,worst/(f*L*L)))
with open('../data/least_prime_ap.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['q','phi','P(q)','P/(phi log q)^2','P/(phi log^2 q)'])
    for r in rows: w.writerow([r[0],r[1],r[2],f"{r[3]:.6f}",f"{r[4]:.6f}"])
R=np.array([(r[3],r[4]) for r in rows])
big=[r for r in rows if r[0]>=100]
print("least prime in AP, q<=",QMAX)
print("  max P/(phi log q)^2 over q>=100:",round(max(r[3] for r in big),5),"at q=",max(big,key=lambda r:r[3])[0])
print("  max P/(phi log^2 q) over q>=100:",round(max(r[4] for r in big),4),"at q=",max(big,key=lambda r:r[4])[0])
print("  max P/(phi log q)^2 over all q>=4:",round(max(r[3] for r in rows if r[0]>=4),5),"at q=",max([r for r in rows if r[0]>=4],key=lambda r:r[3])[0])
# nonresidues and primitive roots
def factor_primes(n):
    out=[]; p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0: n//=p
        p+=1
    if n>1: out.append(n)
    return out
rec_n=[]; rec_g=[]; bn=0; bg=0; maxratio_n=0; maxratio_g=0
small=[int(x) for x in primes[:200]]
for p in primes:
    p=int(p)
    if p<5 or p>PMAX: continue
    e=(p-1)//2
    n=next(a for a in small if pow(a,e,p)==p-1)
    if n>bn: bn=n; rec_n.append((p,n))
    maxratio_n=max(maxratio_n,n/math.log(p)**2)
    if p<=PMAX//10:
        fs=factor_primes(p-1); g=2
        while any(pow(g,(p-1)//f,p)==1 for f in fs): g+=1
        if g>bg: bg=g; rec_g.append((p,g))
        maxratio_g=max(maxratio_g,g/math.log(p)**2)
with open('../data/nonresidue_primroot_records.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['kind','p','value','value/log^2 p','value/(log p loglog p)'])
    for p,n in rec_n: w.writerow(['n_p',p,n,f"{n/math.log(p)**2:.5f}",f"{n/(math.log(p)*math.log(math.log(p))):.5f}"])
    for p,g in rec_g: w.writerow(['g(p)',p,g,f"{g/math.log(p)**2:.5f}",f"{g/(math.log(p)*math.log(math.log(p))):.5f}"])
print("n_p records:",rec_n[-6:])
print("  max n_p/log^2 p over 5<=p<=PMAX:",round(maxratio_n,4))
print("g(p) records:",rec_g[-6:])
print("  max g(p)/log^2 p over 5<=p<=PMAX/10:",round(maxratio_g,4))
