"""The law of X_RH = sum_k E_k / gamma_k^2: cumulants from zeros, density by Fourier inversion of
E exp(itX) = prod (1 - it/gamma^2)^{-1} = xi(1/2)/xi(1/2+sqrt(-it)), and a Monte Carlo check."""
import numpy as np, mpmath as mp, json
g = np.load('../gammas.npy'); T = float(g[-1])
def tail(p):
    return float(mp.quad(lambda t: t**(-2*p)*mp.log(t/(2*mp.pi))/(2*mp.pi), [T, mp.inf]))
s = {p: float(np.sum(g**(-2.0*p)) + tail(p)) for p in range(1, 5)}
cum = {p: float(mp.factorial(p-1))*s[p] for p in range(1, 5)}
print('power sums', s); print('cumulants', cum)
ts = np.arange(0, 2.0e5, 1.0)
logphi = np.zeros(len(ts), complex)
for gk in g:
    logphi -= np.log(1 - 1j*ts/gk**2)
logphi += 1j*ts*tail(1) - 0.5*ts**2*tail(2)      # zeros above the 1500th, to second order
phi = np.exp(logphi)
print('|phi| at t=1e3,1e4,1e5', abs(phi[1000]), abs(phi[10000]), abs(phi[100000]))
xs = np.linspace(0.0, 0.08, 1601)
w = np.ones(len(ts)); w[0] = 0.5
f = np.array([np.real(np.sum(w*phi*np.exp(-1j*ts*x)))/np.pi for x in xs])   # dt = 1
dx = xs[1]-xs[0]
mass = f.sum()*dx; mean = (xs*f).sum()*dx
print('mass', mass, 'mean', mean, 'mode', xs[np.argmax(f)], 'peak', f.max(), 'min f', f.min())
# check against the cdf identity P(X <= x) = E-value at the first atom: tail ~ C exp(-gamma_1^2 x)
rng = np.random.default_rng(7); M = 400000
X = np.zeros(M)
for gk in g: X += rng.exponential(size=M)/gk**2
X += tail(1)
hist, edges = np.histogram(X, bins=160, range=(0, 0.08), density=True)
mid = (edges[1:]+edges[:-1])/2
print('MC mean', X.mean(), 'var', X.var(), 'max |hist - f|', np.abs(hist-np.interp(mid, xs, f)).max())
# right tail: f(x) ~ c1 exp(-g1^2 x), c1 = g1^2 prod_{j>1} (1 - g1^2/g_j^2)^{-1}
c1 = g[0]**2*np.exp(-np.sum(np.log(1 - g[0]**2/g[1:]**2)))
for x in [0.04, 0.06, 0.08]:
    i = np.argmin(abs(xs-x)); print('tail check x', x, f[i], c1*np.exp(-g[0]**2*x))
q = {pp: float(np.quantile(X, pp)) for pp in [0.01, 0.5, 0.99]}
np.savez('xrh.npz', xs=xs, f=f, mid=mid, hist=hist)
json.dump(dict(s=s, cum=cum, mass=float(mass), mean=float(mean), mode=float(xs[np.argmax(f)]), peak=float(f.max()), mc_mean=float(X.mean()), mc_var=float(X.var()), c1=float(c1), quantiles=q, skew=cum[3]/cum[2]**1.5, exkurt=cum[4]/cum[2]**2), open('xrh.json', 'w'), indent=1)
print(q, 'skew', cum[3]/cum[2]**1.5, 'exkurt', cum[4]/cum[2]**2)
