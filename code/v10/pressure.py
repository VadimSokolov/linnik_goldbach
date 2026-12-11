"""Pressure of the dyadic sum under the doubling map, rate function, and c1(sigma).
Transfer operator in the Fourier basis: M[n,m] = I_{2n-m}(r) exp(-i(2n-m)theta)."""
import numpy as np
from scipy.special import ive
from scipy.optimize import minimize_scalar, brentq, minimize
LOG2=np.log(2.0)
def pressure(r,theta=0.0,N=48):
    """P = log spectral radius of f -> (1/2) sum_{2y=x} exp(r cos(2 pi y - theta)) f(y)."""
    if r==0: return 0.0
    n=np.arange(-N,N+1)
    K=2*n[:,None]-n[None,:]
    M=ive(np.abs(K),r)*np.exp(-1j*K*theta)      # scaled by exp(-r)
    ev=np.linalg.eigvals(M)
    return float(np.log(np.max(np.abs(ev)))+r)
def rate_dir(c,theta=0.0):
    """Legendre transform along the ray of direction theta (upper bound for I(c e^{i theta}))."""
    f=lambda r: -(r*c-pressure(r,theta))
    res=minimize_scalar(f,bounds=(0,200),method='bounded',options={'xatol':1e-10})
    return -res.fun
def rate_full(c,phi):
    """Full two dimensional Legendre transform I(v), v=c e^{i phi}."""
    def f(z):
        r=np.hypot(z[0],z[1]); th=np.arctan2(z[1],z[0])
        return -(c*(z[0]*np.cos(phi)+z[1]*np.sin(phi))-pressure(r,th))
    best=None
    for r0 in (1.0,4.0,10.0):
        res=minimize(f,[r0*np.cos(phi),r0*np.sin(phi)],method='Nelder-Mead',options={'xatol':1e-9,'fatol':1e-12,'maxiter':4000})
        if best is None or res.fun<best.fun: best=res
    return -best.fun
def c1_of_sigma(sigma):
    target=(2*sigma-1)*LOG2
    return brentq(lambda c: rate_dir(c)-target,0.05,0.999,xtol=1e-10)
if __name__=="__main__":
    for N in (24,32,48,64): print("N",N,[round(pressure(r,0,N),12) for r in (1,5,20,60)])
    for s in (0.75,19/24,0.8): print("sigma",s,"c1",c1_of_sigma(s))
