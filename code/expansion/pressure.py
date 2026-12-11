"""Exact large deviation exponent for T_L(alpha)=sum_{nu<=L} e(2^nu alpha).
meas{alpha: |T_L| >= lam L} = 2^{-L E(lam) + o(L)}, E(lam) = min_{|z|=lam} sup_theta (<theta,z> - P(theta)) / log 2,
P(theta) = log spectral radius of the weighted transfer operator of the doubling map (Gartner Ellis)."""
import numpy as np
from scipy.optimize import minimize, minimize_scalar
def make(M):
    x = np.arange(M)/M
    k = np.fft.fftfreq(M, 1/M)
    Finv = np.exp(-2j*np.pi*np.outer(k, x))/M
    E1 = np.real(np.exp(2j*np.pi*np.outer(x/2, k)) @ Finv)
    E2 = np.real(np.exp(2j*np.pi*np.outer((x+1)/2, k)) @ Finv)
    def P(th):
        a, b = th
        g1 = np.exp(a*np.cos(np.pi*x) + b*np.sin(np.pi*x))
        g2 = np.exp(-a*np.cos(np.pi*x) - b*np.sin(np.pi*x))
        A = 0.5*(g1[:, None]*E1 + g2[:, None]*E2)
        return np.log(np.max(np.abs(np.linalg.eigvals(A))))
    return P
P = make(96)
def rate(z, x0=None):
    f = lambda th: -(th[0]*z[0] + th[1]*z[1] - P(th))
    x0 = np.array(z)*4 if x0 is None else x0
    r = minimize(f, x0, method='BFGS', options={'gtol': 1e-10})
    # the objective is concave in theta, but BFGS can stop early when the maximiser is large
    # (lambda near 1); a Nelder-Mead polish from its end point makes the supremum reliable
    r2 = minimize(f, r.x, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 20000})
    if r2.fun < r.fun: r = r2
    return -r.fun, r.x
def E(lam):
    best = None
    for phi in np.linspace(0, np.pi, 13):
        v, th = rate([lam*np.cos(phi), lam*np.sin(phi)])
        if best is None or v < best[0]: best = (v, phi, th)
    v, phi0, th = best
    r = minimize_scalar(lambda p: rate([lam*np.cos(p), lam*np.sin(p)], th)[0], bounds=(max(0, phi0-0.27), min(np.pi, phi0+0.27)), method='bounded', options={'xatol': 1e-8})
    v, th = rate([lam*np.cos(r.x), lam*np.sin(r.x)], th)
    return v/np.log(2), r.x, th
if __name__ == '__main__':
    # usage: pressure.py [all | table | target T ...], where T may be a fraction such as 3/5,
    # so that the table and each target can run as separate cluster jobs
    import sys
    from fractions import Fraction
    from scipy.optimize import brentq
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if mode in ('all', 'table'):
        P2 = make(192)
        for th in [(1, 0), (10, 3), (25, 0)]:
            print('check', th, P(th), P2(th))
        out = []
        for lam in [0.3, 0.4, 0.5, 0.6, 0.7, 0.722428, 0.75, 0.8, 0.85, 0.863665, 0.9, 0.95]:
            e, phi, th = E(lam)
            out.append((lam, e, phi))
            print(f'{lam:.6f} {e:.6f} {phi:.5f} theta={th}', flush=True)
        np.save('pressure_E.npy', np.array(out))
    if mode in ('all', 'target'):
        # invert: lambda with E = 1/2, 7/12, 3/5 and 109/154
        targets = [0.5, 7/12, 3/5, 109/154] if mode == 'all' else [float(Fraction(t)) for t in sys.argv[2:]]
        for target in targets:
            l = brentq(lambda l: E(l)[0]-target, 0.5, 0.95, xtol=1e-9)
            print('E=', target, 'at lambda', l, flush=True)
