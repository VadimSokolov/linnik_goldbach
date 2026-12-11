# Cumulants of log Lambda(1/2+h, chi) for real primitive chi: brackets on the lowest zero.
import mpmath as mp, json
from sympy import kronecker_symbol
mp.mp.dps=40
def make(D):
    q=abs(D); chi=[int(kronecker_symbol(D,n)) for n in range(q)]; a=0 if D>0 else 1
    def Lam(s): return mp.power(q/mp.pi,s/2)*mp.gamma((s+a)/2)*mp.dirichlet(s,chi)
    return Lam
out={}
for D in (-3,-4,5):
    Lam=make(D); L0=Lam(mp.mpf(1)/2)
    c=mp.taylor(lambda h: mp.log(Lam(mp.mpf(1)/2+h)/L0),0,12)
    s=[None]+[(-1)**(k+1)*k*c[2*k] for k in range(1,7)]
    rows=[]
    for k in range(1,7):
        lo=s[k]**(-mp.mpf(1)/(2*k)); up=mp.sqrt(s[k-1]/s[k]) if k>1 else None
        rows.append((k,float(s[k]),float(lo),None if up is None else float(up)))
    # first zero
    f=lambda t: mp.re(Lam(mp.mpf(1)/2+1j*t))
    t=mp.mpf('0.05'); prev=f(t); g1=None
    while t<12:
        t2=t+mp.mpf('0.05'); cur=f(t2)
        if prev*cur<0: g1=mp.findroot(f,(t,t2),solver='anderson'); break
        t,prev=t2,cur
    out[D]={'rows':rows,'gamma1':float(g1),'odd_max':float(max(abs(c[j]) for j in range(1,12,2)))}
    print(D,'gamma1',float(g1),'odd coeff max',out[D]['odd_max'])
    for r in rows: print('  ',r)
json.dump(out,open('lcumulants.json','w'),indent=1)

# Conductor 163 by a Cauchy integral on |h|=0.1 (mp.taylor needs far too many digits there).
def cauchy_coeffs(D,r=mp.mpf('0.1'),N=64,nmax=12):
    Lam=make(D); L0=Lam(mp.mpf(1)/2)
    vals=[mp.log(Lam(mp.mpf(1)/2+r*mp.expjpi(mp.mpf(2*j)/N))/L0) for j in range(N)]
    return [mp.re(sum(vals[j]*mp.expjpi(-mp.mpf(2*j*n)/N) for j in range(N))/N)/r**n for n in range(nmax+1)]
if __name__=='__main__' and True:
    mp.mp.dps=30
    D=-163; c=cauchy_coeffs(D)
    s=[None]+[(-1)**(k+1)*k*c[2*k] for k in range(1,7)]
    Lam=make(D); f=lambda t: mp.re(Lam(mp.mpf(1)/2+1j*t))
    g1=mp.findroot(f,(mp.mpf('0.15'),mp.mpf('0.25')),solver='anderson')
    print(D,'gamma1',g1,'odd max',max(abs(c[j]) for j in range(1,12,2)))
    for k in range(1,7):
        print('  ',k,float(s[k]),float(s[k]**(-mp.mpf(1)/(2*k))),None if k==1 else float(mp.sqrt(s[k-1]/s[k])))
