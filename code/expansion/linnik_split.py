import numpy as np, json
g=np.load('../gammas.npy'); T=g[-1]; tail=(1+np.log(T/(2*np.pi)))/(2*np.pi*T)
t=np.linspace(0,200,40001); dt=t[1]-t[0]; w=np.ones_like(t); w[0]=w[-1]=.5
def prod(sel,frac):
    gg=g[sel]; x=1-(t[:,None]/gg[None,:])**2
    return np.exp(np.sum(np.log(np.abs(x)),1))*np.prod(np.sign(x),1)*np.exp(-frac*tail*t**2)
u=np.linspace(0,5,501)
C=np.cos(np.outer(u,t))
def dens(f): return C@(w*f)*dt/np.pi
res={}
idx=np.arange(len(g))
cases={'all':(idx,1.0),'odd':(idx[0::2],.5),'even':(idx[1::2],.5)}
for k in (3,4,8):
    for r in range(k): cases['mod%d_r%d'%(k,r)]=(idx[r::k],1/k)
cases['drop_first']=(idx[1:],1.0)
cases['first_ten']=(idx[:10],0.0)
for name,(sel,fr) in cases.items():
    f=prod(sel,fr); p=dens(f)
    # sign check where |p| above numerical floor
    floor=1e-13*abs(p[0])
    neg=p[p< -floor]
    res[name]={'p0':float(p[0]),'min':float(p.min()),'n_neg_above_floor':int(len(neg)),
               'first_neg_u':float(u[np.argmax(p< -floor)]) if len(neg) else None,
               'sup|f| t>100':float(np.abs(f[t>100]).max())}
    print(name,res[name])
json.dump(res,open('linnik_split.json','w'),indent=1)
