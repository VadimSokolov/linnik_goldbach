# Linnik laws as GGC; Polya law decomposition experiments.
import numpy as np, json, mpmath as mp
from scipy.integrate import quad
out={}
# 1. positive Linnik (Mittag-Leffler) LT 1/(1+s^a): Thorin density
def u(t,a): return a/np.pi*np.sin(np.pi*a)*t**(1-a)/(t**(2-2*a)+2*t**(2-a)*np.cos(np.pi*a)+t**2)
res=[]
for a in [0.3,0.5,0.8]:
    mass=quad(lambda t:u(t,a),0,1,limit=400)[0]+quad(lambda t:u(t,a),1,np.inf,limit=400)[0]
    errs=[]
    for s in [0.1,1,10]:
        lhs=quad(lambda t:u(t,a)/(t+s),0,1,limit=400)[0]+quad(lambda t:u(t,a)/(t+s),1,np.inf,limit=400)[0]
        errs.append(abs(lhs-a/(s**(1-a)+s)))
    res.append({'alpha':a,'mass':mass,'max_err':max(errs)})
out['mittag_leffler']=res; print(res)
# 2. Polya law: chf Xi(t)/Xi(0)=prod(1-t^2/gamma^2)
g=np.load('../gammas.npy')
mp.mp.dps=25
Xi0=mp.mpf('0.497120778188314')
def Xi(t):
    s=mp.mpf(1)/2+1j*t
    return float(mp.re(0.5*s*(s-1)*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)))
T=g[-1]; tail=(1+np.log(T/(2*np.pi)))/(2*np.pi*T)
def prod(t,sel,frac):
    gg=g[sel]
    return np.prod(1-np.outer(t,1/gg**2)*t[:,None]*0+0,axis=1) if False else np.exp(np.sum(np.log(np.abs(1-(t[:,None]/gg[None,:])**2)),axis=1))*np.prod(np.sign(1-(t[:,None]/gg[None,:])**2),axis=1)*np.exp(-frac*tail*t**2)
tt=np.array([5.,10.,20.,40.,80.])
chk=[(float(t),prod(np.array([t]),slice(None),1.0)[0],Xi(t)/float(Xi0)) for t in tt]
out['product_check']=chk; print(chk)
# no Gaussian factor: exp(l t^2) Xi(t) unbounded
out['xi_decay']=[(float(t),abs(Xi(t))/float(Xi0)) for t in [20,40,60,80,100]]
print(out['xi_decay'])
# split zeros: odd index set A, even set B
t=np.linspace(0,160,32001); dt=t[1]-t[0]
fA=prod(t,slice(0,None,2),0.5); fB=prod(t,slice(1,None,2),0.5)
fall=prod(t,slice(None),1.0)
out['split_sup']={'|fA| at t=40,80,160':[float(abs(fA[np.searchsorted(t,x)])) for x in (40,80,159.9)],
                  '|fB| at t=40,80,160':[float(abs(fB[np.searchsorted(t,x)])) for x in (40,80,159.9)]}
print(out['split_sup'])
u_=np.linspace(0,12,1201)
def ft(f): 
    w=np.ones_like(t); w[0]=w[-1]=0.5
    return np.array([np.sum(w*f*np.cos(x*t))*dt/np.pi for x in u_])
pA=ft(fA); pB=ft(fB); pall=ft(fall)
out['split_density']={'min pA':float(pA.min()),'argmin pA':float(u_[pA.argmin()]),'pA(0)':float(pA[0]),
                      'min pB':float(pB.min()),'argmin pB':float(u_[pB.argmin()]),'pB(0)':float(pB[0]),
                      'min pall':float(pall.min()),'pall(0)':float(pall[0])}
print(out['split_density'])
np.savez('linnik_prob.npz',u=u_,pA=pA,pB=pB,pall=pall,t=t[::40],fA=fA[::40],fB=fB[::40],fall=fall[::40])
json.dump(out,open('linnik_prob.json','w'),indent=1,default=float)
