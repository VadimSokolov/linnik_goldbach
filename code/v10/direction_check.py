"""The level set |G| >= cL: the cheapest direction is the positive real axis.
For v = c e^{i phi}, sup over the ray lambda = r e^{i phi} is a lower bound for I(v),
and at phi = 0 it equals I(v) by the symmetry x -> -x."""
import numpy as np
from pressure import pressure, LOG2
from scipy.optimize import minimize_scalar
def ray(c,phi):
    res=minimize_scalar(lambda r: -(r*c-pressure(r,phi,40)),bounds=(0,80),method='bounded',options={'xatol':1e-8})
    return -res.fun/LOG2
phis=np.linspace(0,np.pi,25)
for c in (0.7163435,0.7777879,0.7894008):
    vals=[ray(c,p) for p in phis]
    print("c",c,"rate/log2 at phi=0:",round(vals[0],6),"min over grid:",round(min(vals),6),"argmin index",int(np.argmin(vals)))
    print("   ",[round(v,3) for v in vals])
