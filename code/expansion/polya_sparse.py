import numpy as np, json
g=np.load('../gammas.npy'); K=len(g); T=g[-1]
S2=(1+np.log(T/(2*np.pi)))/(2*np.pi*T); S4=(1+3*np.log(T/(2*np.pi)))/(18*np.pi*T**3)
t=np.linspace(0,1200,60001); dt=t[1]-t[0]; w=np.ones_like(t); w[0]=w[-1]=.5
u=np.linspace(0,2,81); Cm=np.cos(np.outer(u,t))*(w*dt/np.pi)
def p_of(idx,frac):
    gg=g[idx]; L=np.zeros_like(t); cnt=np.zeros(len(t),int)
    for ch in np.array_split(gg,6):
        L+=np.log(np.abs(1-(t[:,None]/ch[None,:])**2)).sum(1); cnt+=(t[:,None]>ch[None,:]).sum(1)
    f=np.where(cnt%2,-1.,1.)*np.exp(L-(t**2*S2+t**4*S4/2)*frac)
    return Cm@f, abs(f[-1]), np.abs(f[t>t[-1]*0.9]).max()
out={'classes':{},'random':{}}
for k in (8,12,16,24):
    row=[]
    for r in range(k):
        p,end,tailmax=p_of(np.arange(r,K,k),1/k)
        floor=1e-11*abs(p).max(); neg=np.nonzero(p<-floor)[0]
        row.append({'r':r+1,'ok':len(neg)==0,'u_neg':float(u[neg[0]]) if len(neg) else None,'p0':float(p[0]),'tail':float(tailmax)})
    out['classes'][k]=row
    print(k,'fail:',[(x['r'],round(x['p0'],2),x['u_neg']) for x in row if not x['ok']],'maxtail',max(x['tail'] for x in row))
rng=np.random.default_rng(2)
for dens in (0.25,0.125,1/16):
    res=[]
    for trial in range(40):
        idx=np.nonzero(rng.random(K)<dens)[0]
        p,end,tailmax=p_of(idx,dens)
        floor=1e-11*abs(p).max(); neg=np.nonzero(p<-floor)[0]
        res.append({'ok':len(neg)==0,'p0':float(p[0]),'u_neg':float(u[neg[0]]) if len(neg) else None,
                    'first':int(idx[0]+1),'second':int(idx[1]+1),'tail':float(tailmax),
                    'contains_g1':bool(idx[0]==0)})
    out['random'][str(dens)]=res
    bad=[x for x in res if not x['ok']]
    print('dens',dens,'admissible',len(res)-len(bad),'of',len(res),'bad contain g1:',sum(x['contains_g1'] for x in bad),'/',sum(x['contains_g1'] for x in res),
          'bad first indices',sorted(x['first'] for x in bad)[:15],'maxtail',max(x['tail'] for x in res))
json.dump(out,open('polya_sparse.json','w'),indent=1)
