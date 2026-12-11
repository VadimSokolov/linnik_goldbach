import numpy as np, json
exec(open('liliu_region.py').read().split("out = {}")[0])
from scipy.optimize import minimize_scalar, brentq
_P = P
def P(th):
    if not np.all(np.isfinite(th)) or np.max(np.abs(th)) > 80: return 1e6
    try: return _P(th)
    except Exception: return 1e6
def cubic_exp(lam):
    r = lam**2/2
    def rho(phi):
        c = np.cos(phi); lo, hi = 0.0, 2.0
        for _ in range(80):
            mid = (lo+hi)/2
            if mid*mid*(1+r-mid*c) - r < 0: lo = mid
            else: hi = mid
        return lo
    phis = np.linspace(0, 0.6, 13)
    vals = [rate_pt([rho(p)*np.cos(p), rho(p)*np.sin(p)]) for p in phis]
    i = int(np.argmin(vals))
    res = minimize_scalar(lambda p: rate_pt([rho(p)*np.cos(p), rho(p)*np.sin(p)]), bounds=(phis[max(0, i-1)], phis[min(12, i+1)]), method='bounded')
    return res.fun/np.log(2)
out = {}
for target in [0.5, 7/12]:
    lam = brentq(lambda l: cubic_exp(l)-target, 0.6, 0.95, xtol=1e-5)
    out[str(target)] = lam; print(target, lam, flush=True)
json.dump(out, open('liliu_crit.json', 'w'), indent=1)
