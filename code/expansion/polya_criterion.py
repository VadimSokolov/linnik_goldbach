import numpy as np, json
g=np.load('../gammas.npy'); K=len(g); T=g[-1]
tail=(1+np.log(T/(2*np.pi)))/(2*np.pi*T)
t=np.linspace(0,1200,60001); dt=t[1]-t[0]; w=np.ones_like(t); w[0]=w[-1]=.5
S4=(1+3*np.log(T/(2*np.pi)))/(18*np.pi*T**3)
def phi(idx,frac):
    gg=g[idx]; L=np.zeros_like(t); cnt=np.zeros(len(t),int)
    for ch in np.array_split(gg,6):
        L+=np.log(np.abs(1-(t[:,None]/ch[None,:])**2)).sum(1); cnt+=(t[:,None]>ch[None,:]).sum(1)
    return np.where(cnt%2,-1.,1.)*np.exp(L-(t**2*tail+t**4*S4/2)*frac)
def R(idx,frac):
    a=g[idx[0]]; return a*a*(np.sum(1/g[idx[1:]]**2)+frac*tail)
rows=[]
for k in (2,3,4,6,8,12,16,24,32):
    for r in range(k):
        idx=np.arange(r,K,k); f=phi(idx,1/k)
        if abs(f[-1])>1e-8: continue
        p0=np.sum(w*f)*dt/np.pi
        rows.append(('mod%d r%d'%(k,r+1),R(idx,1/k),p0))
rng=np.random.default_rng(3)
for dens in (0.5,0.25,0.125,1/16):
    for trial in range(25):
        idx=np.nonzero(rng.random(K)<dens)[0]; f=phi(idx,dens)
        if abs(f[-1])>1e-8: continue
        rows.append(('rand%.3f'%dens,R(idx,dens),np.sum(w*f)*dt/np.pi))
# gamma_j alone then from m
for j in (1,2,3):
    for m in (5,10,20,40,80):
        idx=np.r_[j-1,np.arange(m-1,K)]; f=phi(idx,1.0)
        rows.append(('g%d+from%d'%(j,m),R(idx,1.0),np.sum(w*f)*dt/np.pi))
rows.sort(key=lambda x:x[1])
agree=sum((x[2]<0)==(x[1]<0.5) for x in rows)
print('cases',len(rows),'criterion agrees',agree)
neg=[x for x in rows if x[2]<0]; pos=[x for x in rows if x[2]>=0]
print('max R among negative p0:',max(x[1] for x in neg)); print('min R among positive p0:',min(x[1] for x in pos))
for x in rows[:40]: print(x[0],round(x[1],3),round(x[2],4))
json.dump([(a,float(b),float(c)) for a,b,c in rows],open('polya_criterion.json','w'),indent=0)
