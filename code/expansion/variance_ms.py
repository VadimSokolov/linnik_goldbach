"""Mean squares of normalized prime, Goldbach and ternary errors against Stieltjes transforms of the Thorin measure.
S_U(a^2) = sum_{gamma>0} 1/(gamma^2 + a^2) = (xi'/xi)(1/2 + a) / (2a)."""
import numpy as np, mpmath as mp, math, json
mp.mp.dps = 30
def dxi(s):
    s = mp.mpf(s)
    return 1/s + 1/(s-1) - mp.log(mp.pi)/2 + mp.digamma(s/2)/2 + mp.zeta(s, derivative=1)/mp.zeta(s)
S = {mp.mpf(1)/2: 1 + mp.euler/2 - mp.log(4*mp.pi)/2}
for a in [mp.mpf(3)/2, mp.mpf(5)/2]: S[a] = dxi(mp.mpf(0.5)+a)/(2*a)
Sq, S9, S25 = [float(S[a]) for a in S]
th = dict(psi=2*Sq, goldbach=4*(Sq-S9), ternary=18*(Sq/12 - S9/8 + S25/24))
g = np.load('../gammas.npy'); rho = 0.5+1j*g
fin = dict(psi=2*np.sum(1/np.abs(rho)**2), goldbach=8*np.sum(1/np.abs(rho*(rho+1))**2), ternary=18*np.sum(1/np.abs(rho*(rho+1)*(rho+2))**2))
print('S(1/4), S(9/4), S(25/4) =', Sq, S9, S25)
print('theory', th); print('1500 zeros', fin)
# data
X = 20_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
lam = np.zeros(X+1); lam[pr] = np.log(pr)
for p in pr[pr <= int(X**.5)]:
    q = p*p
    while q <= X: lam[q] += math.log(p); q *= p
psi = np.cumsum(lam)
L = 1 << int(np.ceil(np.log2(2*X+2)))
F = np.fft.rfft(lam, L); psi2 = np.fft.irfft(F*F, L)[:X+1]; del F
G = np.cumsum(psi2)
xs = np.unique(np.round(np.exp(np.linspace(np.log(1e4), np.log(X), 6000))).astype(int))
xf = xs.astype(float)
L2 = math.log(2*math.pi)
e_psi = (psi[xs] - xf + L2)/np.sqrt(xf)
e_G = (G[xs] - xf**2/2 + 2*xf*L2 - 0.5*psi2[xs])/xf**1.5
t = np.load('ternary_data.npz'); e_T = t['Dn'][t['xs'] >= 1e4]
# exact truncated almost periodic predictions on the same samples
def zsum(w, x, p):
    return np.array([np.real(np.sum(w*xx**(1j*g))) for xx in x])
z_psi = -2*zsum(1/rho, xf, 0)
z_G = -4*zsum(1/(rho*(rho+1)), xf, 0)
xT = t['xs'][t['xs'] >= 1e4].astype(float)
z_T = -6*zsum(1/(rho*(rho+1)*(rho+2)), xT, 0)
out = {}
for k, e, z in [('psi', e_psi, z_psi), ('goldbach', e_G, z_G), ('ternary', e_T, z_T)]:
    out[k] = dict(theory=th[k], zeros1500=float(fin[k]), observed=float(np.mean(e**2)), zero_sum_on_samples=float(np.mean(z**2)), corr=float(np.corrcoef(e, z)[0, 1]))
    print(k, out[k])
json.dump(dict(S=[Sq, S9, S25], out=out), open('variance_ms.json', 'w'), indent=1)
