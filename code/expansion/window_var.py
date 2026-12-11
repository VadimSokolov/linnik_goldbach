"""Variance of window averages of the normalized Goldbach error, primes versus zero sum versus diagonal (LI) prediction."""
import numpy as np, math, json
X = 20_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
lam = np.zeros(X+1); lam[pr] = np.log(pr)
for p in pr[pr <= int(X**.5)]:
    q = p*p
    while q <= X: lam[q] += math.log(p); q *= p
L = 1 << int(np.ceil(np.log2(2*X+2)))
F = np.fft.rfft(lam, L); psi2 = np.fft.irfft(F*F, L)[:X+1]; del F
G = np.cumsum(psi2)
u = np.linspace(np.log(1e4), np.log(X), 20000); xs = np.unique(np.round(np.exp(u)).astype(int)); xf = xs.astype(float)
L2 = math.log(2*math.pi)
e = (G[xs] - xf**2/2 + 2*xf*L2 - 0.5*psi2[xs])/xf**1.5
uu = np.log(xf)
g = np.load('../gammas.npy'); rho = 0.5+1j*g
c = -2/(rho*(rho+1))     # e(u) ~ 2 Re sum c e^{i gamma u}
z = np.array([2*np.real(np.sum(c*np.exp(1j*g*t))) for t in uu])
ug = np.linspace(uu.min(), uu.max(), 20000)
eg = np.interp(ug, uu, e); zg = np.interp(ug, uu, z); du = ug[1]-ug[0]
out = []
for h in [0.05, 0.1, 0.2, 0.4, 0.8, 1.6]:
    k = max(1, int(round(h/du)))
    ker = np.ones(k)/k
    we = np.convolve(eg, ker, 'valid'); wz = np.convolve(zg, ker, 'valid')
    diag = float(np.sum(2*np.abs(c)**2*np.sinc(g*h/(2*np.pi))**2))
    out.append(dict(h=h, primes=float(np.mean(we**2)), zeros=float(np.mean(wz**2)), diagonal=diag))
    print(out[-1], flush=True)
json.dump(out, open('window_var.json', 'w'), indent=1)
