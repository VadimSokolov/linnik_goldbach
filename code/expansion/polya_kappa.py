import numpy as np, json
g=np.load('../gammas.npy'); K=len(g); T=g[-1]
tail=(1+np.log(T/(2*np.pi)))/(2*np.pi*T); S4=(1+3*np.log(T/(2*np.pi)))/(18*np.pi*T**3)
t=np.linspace(0,1200,60001); dt=t[1]-t[0]; w=np.ones_like(t); w[0]=w[-1]=.5
u=np.linspace(0,1.0,101); C=np.cos(np.outer(u,t))*(w*dt/np.pi)
def phi(idx,frac):
    gg=g[idx]; L=np.zeros_like(t); cnt=np.zeros(len(t),int)
    for ch in np.array_split(gg,6):
        L+=np.log(np.abs(1-(t[:,None]/ch[None,:])**2)).sum(1); cnt+=(t[:,None]>ch[None,:]).sum(1)
    return np.where(cnt%2,-1.,1.)*np.exp(L-(t**2*tail+t**4*S4/2)*frac)
res=[]
cases=[('all minus g1',np.arange(1,K),1.0,0)]
for k in (4,6,8,12,16):
    for r in (0,1,2,k//2):
        cases.append(('mod%d r%d minus lowest'%(k,r+1),np.arange(r+k,K,k),1/k,r))
for name,idx,frac,a_i in cases:
    f=phi(idx,frac); p=C@f; p2=-(C@(t**2*f))
    ok=p>1e-9*p[0]
    cut=np.argmin(ok) if not ok.all() else len(u)
    if (p[:cut]<=0).any(): print(name,'B not positive'); continue
    ratio=-p2[:cut]/p[:cut]; kappa=ratio[0]; v=2*(np.sum(1/g[idx]**2)+frac*tail)
    a=g[a_i]
    res.append({'B':name,'argmax_u':float(u[ratio.argmax()]),'u_range':float(u[cut-1]),'kappa':float(kappa),'sup':float(ratio.max()),'kappa*v':float(kappa*v),'a^2':float(a*a),'admissible_pred':bool(a*a>=ratio.max())})
    print(res[-1])
json.dump(res,open('polya_kappa.json','w'),indent=1)
