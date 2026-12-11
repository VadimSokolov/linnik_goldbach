"""Goldbach with primes in prescribed classes: N = p + q, p = a, q = b mod m, N <= X; exceptions and normalized minima."""
import numpy as np, math, json
X = 20_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
L = 1 << int(np.ceil(np.log2(2*X+2)))
C2 = 0.6601618158468696
out = []
cases = [(4, 1, 1), (4, 3, 3), (4, 1, 3), (3, 1, 1), (3, 2, 2), (3, 1, 2), (5, 1, 1), (5, 2, 3), (5, 1, 4), (8, 1, 1), (8, 3, 5)]
n = np.arange(X+1)
for m, a, b in cases:
    va = np.zeros(X+1); vb = np.zeros(X+1)
    pa = pr[pr % m == a]; pb = pr[pr % m == b]
    va[pa] = np.log(pa); vb[pb] = np.log(pb)
    r = np.fft.irfft(np.fft.rfft(va, L)*np.fft.rfft(vb, L), L)[:X+1]
    target = (a+b) % m
    cand = n[(n % m == target) & (n % 2 == 0) & (n >= 6)]
    rc = r[cand]
    exc = cand[rc < 0.5]
    # normalized: expected psi2_{a,b}(N) ~ N S(N) * c_m(N) / phi(m)^2 * phi(m) ... use ratio to the full count psi2 * phi(m)/ ... empirical: compare with N S(N)/phi(m) * local factor
    out.append(dict(m=m, a=a, b=b, exceptions=int(len(exc)), largest=int(exc.max()) if len(exc) else None, first=[int(x) for x in exc[:12]], count_cand=int(len(cand))))
    print(out[-1], flush=True)
json.dump(out, open('restricted.json', 'w'), indent=1)

# pointwise race between r11 and r33 for N = 2 mod 4, and r12 vs r21 analogues mod 3
def rab(m, a, b):
    va = np.zeros(X+1); vb = np.zeros(X+1)
    pa = pr[pr % m == a]; pb = pr[pr % m == b]
    va[pa] = np.log(pa); vb[pb] = np.log(pb)
    return np.fft.irfft(np.fft.rfft(va, L)*np.fft.rfft(vb, L), L)[:X+1]
r11 = rab(4, 1, 1); r33 = rab(4, 3, 3)
Ns = n[(n % 4 == 2) & (n >= 10**6)]
d = (r11[Ns]-r33[Ns])/(r11[Ns]+r33[Ns])
race = dict(mean=float(d.mean()), sd=float(d.std()), frac_pos=float((d > 0).mean()), min=float(d.min()), max=float(d.max()))
# normalized by sqrt: (r11-r33)/sqrt(N log N)
z = (r11[Ns]-r33[Ns])/np.sqrt(Ns*np.log(Ns))
race['z_mean'] = float(z.mean()); race['z_sd'] = float(z.std())
print('race mod 4', race)
r22 = rab(3, 2, 2); r11b = rab(3, 1, 1)
Ns3 = n[(n % 6 == 4) & (n >= 10**6)]   # N = 1 mod 3 even: classes (2,2) only; N = 2 mod 3: (1,1) only -> compare via N=0 mod 3: (1,2),(2,1)
d3 = (r22[Ns3])/(r22[Ns3]+0)
json.dump(dict(cases=out, race4=race), open('restricted.json', 'w'), indent=1)
