# Independent check of the bookkeeping of [R] v2, section III.11:
# Lemma M5 (symbolic), Lemma M6, Lemma M8 with Theorem M (random parameters), Step 4 of Proposition M4.
import sympy as sp, numpy as np, json
rng=np.random.default_rng(7)
# M5 symbolic, two labels and two lifts
a1,a2,g,c,rho,lg,w1,w2=sp.symbols('a1 a2 gamma c rho lg w1 w2',positive=True)
m=2; A=a1+a2; logOm=g+sp.log(sp.pi/rho)-c
S=sum(m*(a*sp.log(a)-a-a*logOm) for a in (a1,a2))
Lc=(w1+w2)+m*sp.log(rho/sp.pi)+m*lg          # w_j stands for <log w_{u,j}>
M=sum(a*(sp.log(a)-1-g+c-w) for a in (a1,a2) for w in (w1,w2))
m5=sp.simplify(sp.expand(sp.expand_log(S-A*Lc+m*A*lg-M,force=True)))
# M6
bad6=0
for _ in range(200000):
    U=10**rng.uniform(-3,6); s=U*rng.uniform(0,1)+1e-12; b=10**rng.uniform(-3,6); X=10**rng.uniform(-3,8); R=X*b*rng.uniform(0,1)+1e-12
    if s*np.log1p(R/s) > np.log1p(X)*(U+b)*(1+1e-12): bad6+=1
# M8 and Theorem M: random parameters obeying all of (H0), worst case c_i = K; mpmath because b is huge
from mpmath import mp, mpf, exp as mexp, log as mlog
mp.dps=40
bad8=0; badM=0; worst=mpf(0); used=0
for _ in range(6000):
    K=mpf(10**rng.uniform(-2,2)); CH=mpf(rng.uniform(0,5)); eK=mpf(rng.uniform(1.5,40)); Cabs=mpf(rng.uniform(0,3)); eL=mpf(rng.uniform(0,2))
    z=79*(1+K)**2*(1+CH)*(1+eK)*mpf(10**rng.uniform(0,2))
    eps=mpf(rng.uniform(0.02,1)); lx=mlog(z)/eps
    if lx>z: continue
    lm=mpf(rng.uniform(0,1))*(mpf(1)/2+eps/2)*lx
    lo=max(lx+lm,mlog(3)); hi=eK*lx
    if lo>hi: continue
    lk=lo+mpf(rng.uniform(0,1))*(hi-lo)
    x=mexp(lx); mm=mpf(int(mexp(lm))) if lm<40 else mexp(lm); mm=max(mm,1)
    if mm>mexp((mpf(1)/2+eps/2)*lx) or x*mm>mexp(lk): continue
    k=mexp(lk); n=mexp(mpf(rng.uniform(0,3))*lx)
    b=max(mpf(1),k/x)*mexp(mpf(rng.uniform(0,1))*z); a=x*b      # k <= a, b >= 1
    T=max(mpf(1),n*mpf(rng.uniform(0.5,1))*z**(-mpf(1)/8) + mpf(rng.uniform(0,1))*n*(1-z**(-mpf(1)/8)/2)); T2=n*(1/z+mpf(rng.uniform(0,1))*(1-1/z))
    if T<n/(2*z**(mpf(1)/8)): continue
    used+=1
    La=2*z*mpf(rng.uniform(0,1)); bp=a/k*mpf(rng.uniform(0,1)); Xpp=a*mpf(rng.uniform(0,1)); A=2*T*a*mpf(rng.uniform(0,1))
    B0=2*n*mm*b*z; Nc=T2*k*b*z*z/n**2; logW=(k-3)*mlog(2)*mpf(rng.uniform(0,1))
    zD=z**Cabs; zL=z**eL
    K0=K*A*(La+mm*mm*La/k)+K*T*a*La+K*mm*(B0+Nc)*zD+K*mm*B0+K*T*a*La*(1+mm/k)
    LoP=K*T*mm*b*zL
    MLo=K*LoP+K*K*T*mm*mm*(a/k+bp)*z+K*Xpp+1
    Vvar=2*K*mm*B0+K*(T*a*La+mm*B0)+K*A*lk
    Usp=K*T*a*La*(2+mm/k)+Vvar+K*mm*B0+MLo
    Err=K0+logW+LoP+MLo+8*mlog(1+mexp(CH*lx))*(Usp+b)+12*b
    E=T*a*(1+mm*mm/k)+mm*(B0+Nc)
    r=Err/(z**3*zD*zL*E); worst=max(worst,r)
    if r>1: bad8+=1
    B=T*mm*b*(T2/n)/2
    if E/B>8*z**(mpf(17)/8)*(x/mm+x*mm/k+mm+k/n**2)*(1+mpf(10)**-20): badM+=1
worst=float(worst)
# Step 4 of M4: layer cake identity on random slopes
bad4=0
for _ in range(20000):
    D=rng.integers(1,9); y=np.sort(rng.normal(0,2,D)); s=rng.normal(0,2); R=max(s-y.min(),0)+rng.uniform(0.1,2)
    th=np.linspace(0,R,200001); Nth=(y[None,:]<(s-th[:,None])).sum(1)
    lhs=np.maximum(s-y,0).sum(); integ=np.trapezoid(Nth,th)
    if abs(lhs-integ)>2e-3*(1+abs(lhs)): bad4+=1
out=dict(M8_samples=used,M5_residual=str(m5),M6_violations=bad6,M8_violations=bad8,M8_worst_ratio=float(worst),ThmM_violations=badM,M4_step4_violations=bad4)
print(json.dumps(out,indent=1)); json.dump(out,open('ledger_check.json','w'),indent=1)
