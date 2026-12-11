import numpy as np, csv, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pressure import pressure, LOG2
plt.rcParams.update({'font.family':'serif','font.size':10,'axes.unicode_minus':False})
d=np.genfromtxt('../data/c1_sigma_frontier.csv',delimiter=',',names=True)
fig,ax=plt.subplots(figsize=(4.6,3.2))
ax.plot(d['sigma'],d['c1'],color='black',lw=1.2)
for s,c,l in ((0.75,0.7163436,'GRH'),(19/24,0.77779,'19/24'),(0.8,0.7894009,'4/5')):
    ax.plot([s],[c],'o',color='black',ms=4); ax.annotate(l,(s,c),textcoords='offset points',xytext=(-28,4))
ax.set_xlabel(r'minor arc exponent $\sigma$'); ax.set_ylabel(r'$c_1$'); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig('../fig_c1_sigma.pdf')
fig,ax=plt.subplots(figsize=(4.6,3.2))
for K,ls in ((5,':'),(6,'--'),(7,'-'),(8,'-.')):
    ax.plot(d['sigma'],d[f'C1max_K{K}'],ls,color='black',lw=1.1,label=f'K = {K}')
ax.axhline(6.7814,color='gray',lw=0.8); ax.text(0.701,6.95,'Lichtman 6.7814',color='gray',fontsize=8)
ax.axhline(8,color='gray',lw=0.8); ax.text(0.701,8.17,'Bombieri Vinogradov 8',color='gray',fontsize=8)
ax.set_ylim(4,14); ax.set_xlabel(r'minor arc exponent $\sigma$'); ax.set_ylabel(r'largest admissible $C_1$'); ax.legend(frameon=False,fontsize=8); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig('../fig_frontier.pdf')
s=np.linspace(0,8,161)
up=np.array([x-pressure(x,0.0) for x in s]); dn=np.array([x-pressure(x,np.pi) for x in s])
fig,ax=plt.subplots(figsize=(4.6,3.2))
ax.plot(s,up,color='black',lw=1.2,label=r'$\varphi(s)=s-P(s)$')
ax.plot(s,dn-s/2,'--',color='black',lw=1.2,label=r'$\psi(s)-s/2$')
ax.axhline(LOG2,color='gray',lw=0.8); ax.text(5.6,0.655,r'$\log 2$',color='gray')
ax.set_xlabel('s'); ax.legend(frameon=False,fontsize=8,loc='lower right'); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig('../fig_exponents.pdf')
# double precision confirmation of the fifth order violation on the downward side
for N in (40,56):
    f=[i*0.5-pressure(i*0.5,np.pi,N) for i in range(14)]
    dd=np.array(f)
    for n in range(5): dd=np.diff(dd)
    print('N',N,'fifth differences of psi, h=0.5:',np.round(dd[:8],8))
f=[i*0.25-pressure(i*0.25,0.0) for i in range(6)]
print('third difference of phi at 0, h=0.25:',np.diff(f,3)[0],'predicted -0.75 h^3 =',-0.75*0.25**3)
h=1e-2; print('P third derivative at 0 approx', (pressure(2*h)-2*pressure(h)+2*pressure(h,np.pi)-pressure(2*h,np.pi))/(2*h**3))
