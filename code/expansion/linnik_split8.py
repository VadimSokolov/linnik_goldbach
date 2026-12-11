import numpy as np, json
g=np.load('../gammas.npy'); T=g[-1]
S2=(1+np.log(T/(2*np.pi)))/(2*np.pi*T)
S4=(1+3*np.log(T/(2*np.pi)))/(18*np.pi*T**3)  # int_T^inf log(x/2pi)/(2pi) x^-4 dx approx
t=np.linspace(0,800,160001); dt=t[1]-t[0]; w=np.ones_like(t); w[0]=w[-1]=.5
u=np.linspace(0,3,301)
res={}
idx=np.arange(len(g))
for k in (8,12,16):
  for r in (0,k//2,k-1):
    sel=idx[r::k]; gg=g[sel]
    lf=np.zeros_like(t); sg=np.ones_like(t)
    for chunk in np.array_split(gg,10):
        x=1-(t[:,None]/chunk[None,:])**2
        lf+=np.sum(np.log(np.abs(x)),1); sg*=np.prod(np.sign(x),1)
    f=sg*np.exp(lf-(t**2*S2+t**4*S4/2)/k)
    p=np.array([np.sum(w*f*np.cos(x*t))*dt/np.pi for x in u])
    floor=1e-12*abs(p[0])
    res['mod%d_r%d'%(k,r)]={'|f(400)|':float(abs(f[50000])),'|f(800)|':float(abs(f[-1])),'p0':float(p[0]),
       'min':float(p.min()),'u_min':float(u[p.argmin()]),'n_neg':int((p<-floor).sum())}
    print(k,r,res['mod%d_r%d'%(k,r)])
json.dump(res,open('linnik_split8.json','w'),indent=1)
