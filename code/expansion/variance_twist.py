import numpy as np, mpmath as mp, math, json
mp.mp.dps = 25
def chi4(n): return [0, 1, 0, -1][n % 4]
def chi3(n): return [0, 1, -1][n % 3]
out = {}
Z = np.load('../L_zeros.npz')
print(Z.files)
X = 20_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
lam = np.zeros(X+1); lam[pr] = np.log(pr)
for p in pr[pr <= int(X**.5)]:
    q = p*p
    while q <= X: lam[q] += math.log(p); q *= p
n = np.arange(X+1)
L = 1 << int(np.ceil(np.log2(2*X+2)))
Fl = np.fft.rfft(lam, L)
for name, q, ch in [('chi4', 4, chi4), ('chi3', 3, chi3)]:
    vals = [ch(k) for k in range(q)]
    Lf = lambda s: mp.dirichlet(s, vals)
    def dLam(s):
        s = mp.mpf(s)
        return mp.log(q/mp.pi)/2 + mp.digamma((s+1)/2)/2 + mp.diff(Lf, s)/Lf(s)
    S1 = dLam(1)/(2*mp.mpf(0.5)); S9 = dLam(2)/(2*mp.mpf(1.5))
    theory = float(S1 - S9)
    chiarr = np.array(vals)[n % q]
    M = np.cumsum(np.fft.irfft(np.fft.rfft(lam*chiarr, L)*Fl, L)[:X+1])
    xs = np.unique(np.round(np.exp(np.linspace(np.log(1e4), np.log(X), 6000))).astype(int)); xf = xs.astype(float)
    LL0 = float(mp.diff(Lf, 0)/Lf(0))
    e = (M[xs] + xf*LL0)/xf**1.5
    key = [k for k in Z.files if name[-1] in k][0]
    g = Z[key]; rho = 0.5+1j*g
    zs = np.array([-2*np.real(np.sum(xx**(1j*g)/(rho*(rho+1)))) for xx in xf])
    fin = float(2*np.sum(1/np.abs(rho*(rho+1))**2))
    out[name] = dict(theory=theory, zeros=fin, nzeros=len(g), observed=float(np.mean(e**2)), zero_sum_on_samples=float(np.mean(zs**2)), corr=float(np.corrcoef(e, zs)[0, 1]))
    print(name, key, out[name])
json.dump(out, open('variance_twist.json', 'w'), indent=1)
