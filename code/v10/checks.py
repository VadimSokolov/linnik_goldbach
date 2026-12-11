import numpy as np
from pressure import *
# 1. quadrature check of the pressure
def quad(lam,L,n=2**20):
    x=(np.arange(n)+0.5)/n; s=np.zeros(n)
    for v in range(L): s+=np.cos(2*np.pi*((2**v*x)%1))
    return np.log(np.mean(np.exp(lam*s)))
for lam in (0.5,1.0,2.0):
    print("lam",lam,"P",pressure(lam),"increments",[round(quad(lam,L+1)-quad(lam,L),8) for L in (8,11,14)])
