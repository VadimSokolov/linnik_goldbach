import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import loggamma
from scipy.signal import fftconvolve
C=dict(navy='#1F3A68',blue='#2B6CB0',rust='#C05621',gold='#C9A24B',forest='#2F855A',plum='#805AD5')
plt.rcParams.update({'font.family':'serif','font.size':10})
F='../../figures/'
g=np.load('../gammas.npy')
# 1. density method
N=2000; M=60*N
s=np.ones(M+1,bool); s[:2]=False
for p in range(2,int(M**.5)+1):
    if s[p]: s[p*p::p]=False
lam=np.zeros(M+1)
for p in np.nonzero(s)[0]:
    pk=p
    while pk<=M: lam[pk]=np.log(p); pk*=p
n=np.arange(M+1)
cs=np.logspace(-1,np.log10(300),70)
Sv=[];Zv=[];Mv=[]
for c in cs:
    z=1/N-1j*c/N
    Sv.append(abs(np.sum(lam*np.exp(-n*z))))
    rho=np.concatenate([0.5+1j*g,0.5-1j*g])
    Zv.append(abs(np.sum(np.exp(loggamma(rho)-rho*np.log(z)))))
    Mv.append(abs(1/z))
fig,ax=plt.subplots(figsize=(6.2,3.4))
ax.loglog(cs,Sv,color=C['navy'],lw=2,label=r'$|S(z)|$, primes')
ax.loglog(cs,Mv,color=C['rust'],lw=1.6,ls='--',label=r'$|1/z|$, pole')
ax.loglog(cs,Zv,color=C['forest'],lw=1.6,label=r'$|\sum_\rho\Gamma(\rho)z^{-\rho}|$, 1500 zeros')
ax.set_xlabel(r'$2\pi\beta N$'); ax.set_ylabel('size'); ax.legend(frameon=False,fontsize=8)
ax.set_title(r'$z=1/N-2\pi i\beta$, $N=2000$',fontsize=9)
fig.tight_layout(); fig.savefig(F+'density_linnik.pdf'); plt.close(fig)
# 2. Polya splits
T=g[-1]; S2=(1+np.log(T/(2*np.pi)))/(2*np.pi*T); S4=(1+3*np.log(T/(2*np.pi)))/(18*np.pi*T**3)
t=np.linspace(0,800,160001); dt=t[1]-t[0]; w=np.ones_like(t); w[0]=w[-1]=.5
u=np.linspace(0,0.8,161); idx=np.arange(len(g))
def dens(sel,k):
    lf=np.zeros_like(t); sg=np.ones_like(t)
    for ch in np.array_split(g[sel],10):
        x=1-(t[:,None]/ch[None,:])**2; lf+=np.sum(np.log(np.abs(x)),1); sg*=np.prod(np.sign(x),1)
    f=sg*np.exp(lf-(t**2*S2+t**4*S4/2)/k)
    return np.array([np.sum(w*f*np.cos(x*t))*dt/np.pi for x in u])
fig,ax=plt.subplots(figsize=(6.2,3.4))
for sel,k,lab,col,ls in [(idx,1,'all zeros (Riemann kernel)',C['navy'],'-'),(idx[0::2],2,'odd indices',C['blue'],'-'),
                         (idx[1::2],2,'even indices',C['plum'],'-'),(idx[4::8],8,r'index $5$ mod $8$',C['forest'],'--'),
                         (idx[0::8],8,r'index $1$ mod $8$ (contains $\gamma_1$)',C['rust'],'-')]:
    ax.plot(u,dens(sel,k),color=col,ls=ls,lw=1.6,label=lab)
ax.axhline(0,color='0.5',lw=.6); ax.set_xlabel('$u$'); ax.set_ylabel('density')
ax.legend(frameon=False,fontsize=7.5); fig.tight_layout(); fig.savefig(F+'polya_split.pdf'); plt.close(fig)
# 3. Schnirelmann ratios for cubes
X=20000; pw=np.zeros(X+1); m=0
while m**3<=X: pw[m**3]=1; m+=1
I=pw.copy(); fig,ax=plt.subplots(figsize=(6.2,3.2))
cols=[C['rust'],C['gold'],C['forest'],C['blue'],C['plum'],C['navy']]
for s_ in range(2,10):
    I=(fftconvolve(I,pw)[:X+1]>0.5).astype(float)
    if s_>=4:
        r=np.cumsum(I[1:])/np.arange(1,X+1)
        ax.semilogx(np.arange(1,X+1),r,color=cols[s_-4],lw=1.4,label='$s=%d$'%s_)
ax.set_xlabel('$n$'); ax.set_ylabel(r'$A_s(n)/n$'); ax.set_ylim(0,1.02)
ax.legend(frameon=False,fontsize=8,ncol=3,loc='lower right'); fig.tight_layout(); fig.savefig(F+'schnirelmann_cubes.pdf'); plt.close(fig)
print('ok')
