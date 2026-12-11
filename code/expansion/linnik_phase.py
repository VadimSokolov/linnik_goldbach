import numpy as np, json
from scipy.special import loggamma
g=np.load('../gammas.npy'); EG=0.5772156649
N=2000
out=[]
for c in [1,3,10,30,100,300]:
    z=1/N-1j*c/N; az=abs(z); delta=np.arctan(1/c)
    rho=np.concatenate([0.5+1j*g,0.5-1j*g])
    terms=np.exp(loggamma(rho)-rho*np.log(z))
    actual=abs(terms.sum())
    # exact modulus check: |z|^{-1/2} sqrt(pi/cosh(pi g)) e^{phi g}, phi=arctan(c)
    mods=np.abs(terms[len(g):])  # gamma negative side (rho=1/2-ig)
    phi=np.arctan(c)
    pred_mod=az**-0.5*np.sqrt(np.pi/np.cosh(np.pi*g))*np.exp(phi*g)
    relerr=np.max(np.abs(mods/pred_mod-1))
    triangle=np.abs(terms).sum()
    rms=np.sqrt((np.abs(terms)**2).sum())
    # asymptotic for sum_{gamma>0} e^{-delta gamma}
    S_num=np.exp(-delta*g).sum()
    S_asym=(np.log(1/(2*np.pi*delta))-EG)/(2*np.pi*delta)+7/8
    out.append(dict(c=c,actual=actual,triangle=triangle,rms=rms,ratio_actual_rms=actual/rms,modulus_relerr=relerr,
                    sum_exp=S_num,sum_exp_asym=S_asym,tail_ok=bool(np.exp(-delta*g[-1])<1e-3)))
    print(out[-1])
json.dump(out,open('linnik_phase.json','w'),indent=1,default=float)
