"""Ternary Goldbach: r3(n) for odd n <= X, G3(x) against the zero sum -3 sum x^{rho+2}/(rho(rho+1)(rho+2))."""
import numpy as np, json, math
X = 6_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
lam = np.zeros(X+1); lam[pr] = np.log(pr)
for p in pr[pr <= int(X**.5)]:
    q = p*p
    while q <= X: lam[q] += math.log(p); q *= p
L = 1 << int(np.ceil(np.log2(3*X+3)))
F = np.fft.rfft(lam, L)
r2 = np.fft.irfft(F*F, L)[:X+1]
r3 = np.fft.irfft(F*F*F, L)[:X+1]
# singular series for odd n
def S3(n):
    out = 1.0
    m = n; p = 2
    fac = set()
    while p*p <= m:
        while m % p == 0: fac.add(p); m //= p
        p += 1
    if m > 1: fac.add(m)
    return fac
C3 = 1.0
for p in pr[pr < 10**6]:
    C3 *= 1 + 1/(p-1)**3
print('C3 (product over all p of 1+1/(p-1)^3) =', C3)
odd = np.arange(10_001, X+1, 2)
rng = np.random.default_rng(3)
samp = np.sort(rng.choice(odd, 40000, replace=False))
ratios = []
for n in samp:
    fac = S3(int(n))
    Sn = C3
    for p in fac:
        Sn *= (1 - 1/(p-1)**2)/(1 + 1/(p-1)**3)
    ratios.append(r3[n]/(Sn*n*n/2))
ratios = np.array(ratios)
blocks = {}
for lo in [10**4, 10**5, 10**6, 3*10**6]:
    m = (samp >= lo) & (samp < 2*lo)
    blocks[lo] = dict(min=float(ratios[m].min()), max=float(ratios[m].max()), sd=float(ratios[m].std()), mean=float(ratios[m].mean()), count=int(m.sum()))
print(blocks)
# averaged ternary count
G3 = np.cumsum(r3)
g = np.load('../gammas.npy')
rho = 0.5 + 1j*g
xs = np.unique(np.round(np.exp(np.linspace(np.log(1e3), np.log(X), 1200))).astype(int))
xs = np.unique(np.concatenate([xs, xs+1])); xs = xs[xs <= X]
D = G3[xs] - xs.astype(float)**3/6
H = np.array([-6*np.real(np.sum(x**(rho+2)/(rho*(rho+1)*(rho+2)))) for x in xs.astype(float)])
lin = -1.5*math.log(2*math.pi)*xs.astype(float)**2
endp = 0.5*r3[xs]
E2 = (D - H)/xs.astype(float)**2
E2b = (D - H - lin - endp)/xs.astype(float)**2
Dn = (D - lin - endp)/xs**2.5; Hn = H/xs**2.5
m = xs >= 1e4
corr = float(np.corrcoef(Dn[m], Hn[m])[0, 1])
corr_raw = float(np.corrcoef((D/xs**2.5)[m], Hn[m])[0, 1])
print('corr raw', corr_raw, 'corr after x^2 and endpoint terms', corr)
print('mean (D-H)/x^2', float(E2[m].mean()), 'prediction -3/2 log 2pi + 1/4 =', -1.5*math.log(2*math.pi)+0.25)
print('mean endpoint/x^2', float((endp/xs**2.)[m].mean()), 'residual after both: mean', float(E2b[m].mean()), 'sd', float(E2b[m].std()))
odd = (xs % 2 == 1) & m; even = (xs % 2 == 0) & m
print('mean (D-H)/x^2 odd x', float(E2[odd].mean()), 'even x', float(E2[even].mean()))
# spectrum
u = np.log(xs[m]); 
grid = np.linspace(u.min(), u.max(), 4096); Di = np.interp(grid, u, Dn[m])
Di = (Di - Di.mean())*np.hanning(len(Di))
freq = np.fft.rfftfreq(len(grid), grid[1]-grid[0])*2*np.pi
amp = np.abs(np.fft.rfft(Di))
peaks = [float(freq[i]) for i in range(1, len(amp)-1) if amp[i] > amp[i-1] and amp[i] > amp[i+1] and amp[i] > 0.15*amp[1:].max() and freq[i] < 40]
print('peaks', peaks)
np.savez('ternary_data.npz', xs=xs, Dn=Dn, Hn=Hn, E2=E2, E2b=E2b, samp=samp, ratios=ratios, freq=freq, amp=amp)
json.dump(dict(C3=C3, blocks={str(k): v for k, v in blocks.items()}, corr=corr, corr_raw=corr_raw, mean_E2=float(E2[m].mean()), mean_E2_odd=float(E2[odd].mean()), mean_E2_even=float(E2[even].mean()), resid_mean=float(E2b[m].mean()), resid_sd=float(E2b[m].std()), peaks=peaks), open('ternary_results.json', 'w'), indent=1)
