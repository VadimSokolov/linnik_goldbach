# Which subsets A of zeta ordinates give a positive definite phi_A(t)=prod_A (1-t^2/g^2)?
import numpy as np, json
g=np.load('../gammas.npy').astype(np.float64); K=len(g); T=g[-1]
S2=(1+np.log(T/(2*np.pi)))/(2*np.pi*T); S4=(1+3*np.log(T/(2*np.pi)))/(18*np.pi*T**3)
t=np.linspace(0,600,30001).astype(np.float64); dt=t[1]-t[0]
w=np.ones_like(t); w[0]=w[-1]=.5
M=np.log(np.abs(1-(t[:,None]/g[None,:])**2))   # 30001 x 1500 float64
below=(t[:,None]>g[None,:])
u=np.linspace(0,3,121); Cm=np.cos(np.outer(u,t))*(w*dt/np.pi)
def p_of(mask,tailfrac):
    L=M@mask.astype(np.float64)
    sg=np.where((below@mask.astype(np.int64))%2==1,-1.0,1.0)
    f=sg*np.exp(L-(t**2*S2+t**4*S4/2)*tailfrac)
    return Cm@f, abs(f[-1])
def verdict(p):
    floor=1e-11*max(abs(p[0]),1e-300)
    neg=np.nonzero(p<-floor)[0]
    return (len(neg)==0), (float(u[neg[0]]) if len(neg) else None), float(p[0])
out={}
# (a) drop the first m-1 zeros
res=[]
for m in [2,3,4,5,6,8,10,15,20,30,50,100]:
    mask=np.zeros(K,bool); mask[m-1:]=True
    p,end=p_of(mask,1.0); ok,u0,p0=verdict(p); res.append((m,ok,u0,p0,end))
out['drop_first']=res; print('drop',res)
# (b) gamma_1 plus zeros from index m on
res=[]
for m in [2,3,4,5,6,7,8,9,10,12,15,20]:
    mask=np.zeros(K,bool); mask[0]=True; mask[m-1:]=True
    p,end=p_of(mask,1.0); ok,u0,p0=verdict(p); res.append((m,ok,u0,p0,end))
out['g1_then_from_m']=res; print('g1+',res)
# (c) gamma_j alone then from m: gap after lowest zero, for lowest = gamma_j
res=[]
for j in [1,2,3,5,10]:
    for gapz in [1,2,3,4,5,6,8]:
        mask=np.zeros(K,bool); mask[j-1]=True; mask[j-1+gapz:]=True
        p,end=p_of(mask,1.0); ok,u0,p0=verdict(p); res.append((j,gapz,ok,u0,p0))
out['gap_after_lowest']=res
for r in res: print('gap',r)
# (d) random half subsets
rng=np.random.default_rng(1); res=[]
for trial in range(200):
    mask=rng.random(K)<0.5
    p,end=p_of(mask,0.5); ok,u0,p0=verdict(p)
    idx=np.nonzero(mask)[0]
    first=idx[0]; gap=g[idx[1]]-g[idx[0]]
    # largest ratio of consecutive A-zeros among first 20
    gaps=np.diff(g[idx[:20]]); 
    res.append({'ok':ok,'u_neg':u0,'p0':p0,'first_index':int(first+1),'gap1':float(gap),'maxgap20':float(gaps.max()),'end':end})
out['random_half']=res
oks=[r for r in res if r['ok']]; bads=[r for r in res if not r['ok']]
print('random half: admissible',len(oks),'of',len(res))
print('bad at origin',sum(1 for r in bads if r['u_neg']==0.0),'bad elsewhere',sum(1 for r in bads if r['u_neg']!=0.0))
print('maxgap20 ok range',min(r['maxgap20'] for r in oks) if oks else None,max(r['maxgap20'] for r in oks) if oks else None)
print('maxgap20 bad range',min(r['maxgap20'] for r in bads) if bads else None,max(r['maxgap20'] for r in bads) if bads else None)
print('max end',max(r['end'] for r in res))
json.dump(out,open('polya_admissible.json','w'),indent=1,default=float)
