# Linnik's density method: explicit formula with the Gamma kernel,
# S(z)=sum Lambda(n) chi(n) e^{-nz} = delta/z - sum_rho Gamma(rho) z^{-rho} + small.
import numpy as np, json, mpmath as mp
from scipy.special import loggamma
mp.mp.dps=20
g=np.load('../gammas.npy')
Lz=np.load('../L_zeros.npz')
def vonmangoldt(M):
    lam=np.zeros(M+1)
    s=np.ones(M+1,bool); s[:2]=False
    for p in range(2,int(M**.5)+1):
        if s[p]: s[p*p::p]=False
    for p in np.nonzero(s)[0]:
        pk=p
        while pk<=M: lam[pk]=np.log(p); pk*=p
    return lam
N=2000; M=80*N
lam=vonmangoldt(M); n=np.arange(M+1)
def S(z,chi=None):
    w=lam if chi is None else lam*chi
    return np.sum(w*np.exp(-n*z))
def zsum(z,gam,T=None):
    gam=np.asarray(gam); 
    if T is not None: gam=gam[gam<=T]
    rho=np.concatenate([0.5+1j*gam,0.5-1j*gam])
    return np.sum(np.exp(loggamma(rho)-rho*np.log(z)))
F_m1=complex(-mp.diff(mp.zeta,-1)/mp.zeta(-1))   # -zeta'/zeta(-1)
out={'N':N,'zeta':[]}
for c in [0,1,3,10,30,100,300]:
    beta=c/(2*np.pi*N); z=1/N-2j*np.pi*beta
    s=S(z)
    row={'2pi beta N':c,'|S|':abs(s),'|1/z|':abs(1/z),'argz':float(np.angle(z))}
    for T in [100,500,1000,1981]:
        rhs=1/z-zsum(z,g,T)-np.log(2*np.pi)-z*F_m1
        row['err_T%d'%T]=abs(s-rhs)
    row['|zero sum|']=abs(zsum(z,g))
    out['zeta'].append(row); print(row)
# twisted to a/q=1/3 with chi_-3 zeros
chi3=np.zeros(M+1); chi3[n%3==1]=1; chi3[n%3==2]=-1
chi0=np.zeros(M+1); chi0[n%3!=0]=1
lam3=lam*(n%3==0)  # powers of 3
L3=lambda s: mp.dirichlet(s,[0,1,-1])
F0=complex(-mp.diff(L3,0)/L3(0))
out['third']=[]
for c in [0,1,3,10,30]:
    beta=c/(2*np.pi*N); z=1/N-2j*np.pi*beta
    direct=np.sum(lam*np.exp(-n*(z-2j*np.pi/3)))
    # e(n/3)=(1/2)(-chi0(n)+i sqrt3 chi_-3(n)) for 3 not dividing n; n=3^k gives e(0)=1 ... e(3^k/3)=1
    z0=1/z-zsum(z,g)-np.log(2*np.pi)-z*F_m1          # zeta sum
    p3=np.sum(lam3*np.exp(-n*z))                     # prime power 3 part
    zchi0=z0-p3
    zchi3=-zsum(z,Lz['chi_-3'])+F0                     # odd character: s=0 term -L'/L(0)
    model=0.5*(-zchi0+1j*np.sqrt(3)*zchi3)+p3
    row={'2pi beta N':c,'|direct|':abs(direct),'main |-(1/2)/z|':abs(0.5/z),
         'err':abs(direct-model),'|chi_-3 zero sum|':abs(zsum(z,Lz['chi_-3'])),'|zeta zero sum|':abs(zsum(z,g))}
    out['third'].append(row); print(row)
json.dump(out,open('density_linnik.json','w'),indent=1)
