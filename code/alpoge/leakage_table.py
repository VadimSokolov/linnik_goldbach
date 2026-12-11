"""Admissible beta for the leakage theorem.

c(delta) = min{ I((1+delta)^{-1/2}), I((1+delta)^{1/2}) },  I(x) = x - 1 - log x,
beta_min(delta, theta) = 1 + (1 - theta)/(exp(c) - 1),
beta_max(theta) with only the first ordinate:  ((gamma_1^2)/(1-theta) + 1 + theta)/2,
beta_max with RH verified to height T0 = 3e12: T0^2/(2(1-theta)) (order of magnitude).
Also the margin per unit L of the lower bound over the two upper bounds.
"""
import json
import numpy as np

I = lambda x: x - 1 - np.log(x)
g1 = 14.134725141734693
T0 = 3e12
rows = []
for theta in (0.5, 0.6):
    for delta in (0.1, 0.15, 0.2, 0.25, 1/3, 0.5, 1.0):
        c = min(I((1+delta)**-0.5), I((1+delta)**0.5))
        bmin = 1 + (1-theta)/np.expm1(c)
        bmax1 = (g1**2/(1-theta) + 1 + theta)/2
        rows.append(dict(theta=theta, delta=round(delta, 4), c=c, beta_min=bmin,
                         beta_max_first_zero=bmax1, ok_first_zero=bool(bmin < bmax1),
                         beta_max_verified=T0**2/(2*(1-theta))))
for r in rows:
    print(f"theta={r['theta']:.2f} delta={r['delta']:.3f} c={r['c']:.5f} "
          f"beta_min={r['beta_min']:.1f} beta_max(g1)={r['beta_max_first_zero']:.1f} ok={r['ok_first_zero']}")

# smallest delta allowed with only gamma_1 known, theta = 1/2
from scipy.optimize import brentq
def f(delta, theta=0.5):
    c = min(I((1+delta)**-0.5), I((1+delta)**0.5))
    return 1 + (1-theta)/np.expm1(c) - (g1**2/(1-theta) + 1 + theta)/2
dmin = brentq(f, 0.05, 1.0)
print("delta_min(theta=1/2, first zero only) =", dmin)

# rates per unit n at beta = 30, delta = 1/2, theta = 1/2, beta0 = 0.75 and 0.51
out = {"table": rows, "delta_min_first_zero_theta_half": dmin, "rates": []}
beta, delta, theta = 30.0, 0.5, 0.5
c = min(I((1+delta)**-0.5), I((1+delta)**0.5))
for b0 in (0.75, 0.6, 0.51):
    lower = -np.log(beta - b0)
    up_win = -np.log(beta - theta)
    up_leak = -np.log(beta - 1) - c
    out["rates"].append(dict(beta0=b0, lower=lower, window=up_win, leakage=up_leak,
                             margin=lower - max(up_win, up_leak)))
    print(f"beta0={b0}: lower {lower:.5f} window {up_win:.5f} leakage {up_leak:.5f} margin {lower-max(up_win,up_leak):.5f}")
json.dump(out, open("leakage_results.json", "w"), indent=2)
