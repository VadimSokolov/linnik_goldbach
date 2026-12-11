"""Limit criterion near the critical line: D(t)/c -> E(t) = sum_gamma [(t-gamma)^-2 - gamma^-2] as c -> 0,
the sum over all ordinates of both signs.  E evaluated at the midpoint of the first gap from the zeros
below 12 (data/low_zeros.txt); the zeros above 12 add a positive amount below 0.02 at these t."""
import numpy as np
for line in open('../data/low_zeros.txt'):
    f=line.split(); D=int(f[0]); z=np.array([float(x) for x in f[2:]])
    g=np.concatenate([z,-z]); m=(z[0]+z[1])/2
    E=lambda t: float(np.sum((t-g)**-2-g**-2))
    ts=np.linspace(0.05,11.95,2381); ts=ts[np.min(np.abs(ts[:,None]-z[None,:]),axis=1)>0.02]
    vals=np.array([E(t) for t in ts]); k=int(np.argmin(vals))
    print("%5d  gamma1=%.4f gamma2=%.4f  gamma2/gamma1=%.2f  E(mid)=%+.4f  min E=%+.4f at t=%.2f"%(D,z[0],z[1],z[1]/z[0],E(m),vals[k],ts[k]))
