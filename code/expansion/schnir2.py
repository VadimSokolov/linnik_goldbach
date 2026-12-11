import numpy as np, json
from math import ceil, log
from scipy.signal import fftconvolve
out={}
def sumset(a,b,X): return (fftconvolve(a,b)[:X+1]>0.5).astype(float)
def sig(ind): c=np.cumsum(ind[1:]); r=c/np.arange(1,len(ind)); i=r.argmin(); return float(r[i]),int(i+1)
X=10**6
# 1. Schnirelmann vs Mann bounds for k=3,4
for k,smax in [(3,9),(4,19)]:
    pw=np.zeros(X+1); m=0
    while m**k<=X: pw[m**k]=1; m+=1
    I=pw.copy(); rows=[]; best_s=best_m=10**9
    for s in range(2,smax+1):
        I=sumset(I,pw,X); sg,at=sig(I)
        if sg<=0: continue
        sch=s*2*ceil(log(.5)/log(1-sg)) if sg<1 else s
        mann=s*ceil(1/sg-1e-12)
        rows.append({'s':s,'sigma':sg,'at':at,'schnirelmann':sch,'mann':mann})
        best_s=min(best_s,sch); best_m=min(best_m,mann)
    out['k%d'%k]={'rows':rows,'best_schnirelmann':best_s,'best_mann':best_m}
    print(k,best_s,best_m,[(r['s'],round(r['sigma'],4),r['schnirelmann'],r['mann']) for r in rows])
# check Mann on pairs for cubes: sigma(A_s+A_t) vs bounds
pw=np.zeros(X+1); m=0
while m**3<=X: pw[m**3]=1; m+=1
A={1:pw.copy()}
for s in range(2,10): A[s]=sumset(A[s-1],pw,X)
pairs=[]
for s,t in [(2,2),(2,3),(3,3),(2,4),(3,4),(4,4)]:
    a,b,c=sig(A[s])[0],sig(A[t])[0],sig(A[s+t])[0]
    pairs.append({'s':s,'t':t,'sig_s':a,'sig_t':b,'sig_sum':c,'schnir_bound':a+b-a*b,'mann_bound':min(1,a+b)})
out['mann_pairs']=pairs; print(pairs)
# 2. Khinchin essential component: squares added to sums of 4 cubes
sq=np.zeros(X+1); m=0
while m*m<=X: sq[m*m]=1; m+=1
for s in (3,4):
    B=sumset(A[s],sq,X)
    out['ess_%d'%s]={'sigma_A':sig(A[s]),'sigma_A+squares':sig(B),'density_A':float(A[s][1:].mean()),'density_A+sq':float(B[1:].mean())}
    print('ess',s,out['ess_%d'%s])
# 3. primes chain
X=10**7
s=np.ones(X+1,bool); s[:2]=False
for p in range(2,int(X**.5)+1):
    if s[p]: s[p*p::p]=False
P=s.astype(float); r=np.rint(fftconvolve(P,P)[:X+1])
ev=np.arange(4,X+1,2)
# singular series for even n: 2C2 prod_{p|n,p>2}(p-1)/(p-2)
C2=0.6601618158468696
Sg=np.full(X+1,2*C2)
for p in np.nonzero(s)[0]:
    if p==2: continue
    Sg[::p]*= (p-1)/(p-2)
S=Sg[ev]; ES=S.mean(); ES2=(S**2).mean()
re=r[ev]
d_cs_true=(re.sum())**2/(len(ev)*(re**2).sum())
out['primes']={'E_S':ES,'E_S2':ES2,'ratio (ES)^2/ES2':ES**2/ES2,'CS_true_evens':d_cs_true,
   'chain':[]}
for C in [1,1.5,2,3.3907,4,6.78]:
    d=ES**2/(C**2*ES2); h=ceil(1/d)
    out['primes']['chain'].append({'C':C,'density_bound_evens':d,'copies':h,'primes_even':2*h,'primes_all':2*h+1})
print(out['primes'])
json.dump(out,open('schnir2.json','w'),indent=1)
