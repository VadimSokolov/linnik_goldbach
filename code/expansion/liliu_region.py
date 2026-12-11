"""Exact large deviation exponent for the Li and Liu regions D_lambda: x <= beta, (x^2+y^2)(1+r-x) <= r, r = lambda^2/2.
beta_lambda is not given here; we compute inf of I over the complement of the cubic region alone and over the cubic region cut at x<=beta for a range of beta."""
import numpy as np, json
exec(open('pressure.py').read().split("if __name__")[0])
from scipy.optimize import minimize_scalar
def rate_pt(z, th0=None):
    v, th = rate(z, th0); return v
out = {}
for lam in [25/32, 5/6]:
    r = lam**2/2
    # boundary of cubic: polar, for angle phi solve rho^2 (1+r-rho cos phi) = r
    def rho(phi):
        c = np.cos(phi)
        f = lambda R: R*R*(1+r-R*c) - r
        lo, hi = 0.0, 2.0
        for _ in range(80):
            mid = (lo+hi)/2
            if f(mid) < 0: lo = mid
            else: hi = mid
        return lo
    phis = np.linspace(0, np.pi, 37)
    vals = [rate_pt([rho(p)*np.cos(p), rho(p)*np.sin(p)]) for p in phis]
    i = int(np.argmin(vals))
    res = minimize_scalar(lambda p: rate_pt([rho(p)*np.cos(p), rho(p)*np.sin(p)]), bounds=(phis[max(0, i-1)], phis[min(36, i+1)]), method='bounded')
    cubic_min = res.fun/np.log(2)
    # vertical cut x = beta: rate along the line x=beta inside cubic is minimized at y=0: I(beta,0)
    betas = np.linspace(0.5, rho(0), 8)
    cut = [(float(b), float(rate_pt([b, 0.0])/np.log(2))) for b in betas]
    out[str(lam)] = dict(rho0=rho(0), cubic_boundary_min=float(cubic_min), at_phi=float(res.x), disc=float(E(lam)[0]), cut=cut)
    print(lam, out[str(lam)], flush=True)
json.dump(out, open('liliu_region.json', 'w'), indent=1)
