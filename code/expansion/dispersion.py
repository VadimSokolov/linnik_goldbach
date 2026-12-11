"""Linnik's problem n = p + x^2 + y^2: R(n) = sum_{p<n} r_2(n-p) against the Hardy Littlewood Linnik prediction."""
import numpy as np, math, json
X = 4_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
sq = np.zeros(X+1); r = np.arange(0, int(X**.5)+1); sq[r*r] = 2; sq[0] = 1   # x in Z: 0 once, +-x
L = 1 << int(np.ceil(np.log2(2*X+2)))
Fs = np.fft.rfft(sq, L); r2 = np.rint(np.fft.irfft(Fs*Fs, L)[:X+1])
P = s.astype(float)
R = np.rint(np.fft.irfft(np.fft.rfft(P, L)*np.fft.rfft(r2, L), L)[:X+1])
pi_n = np.cumsum(P)
chi = lambda p: 0 if p % 2 == 0 else (1 if p % 4 == 1 else -1)
small = pr[pr < 100000]
C0 = 1.0
for p in small[1:]:
    c = chi(int(p)); C0 *= 1 + c/(p*(p-1))
print('C0 = prod (1 + chi(p)/(p(p-1))) =', C0)
def C(n):
    v = C0; m = n
    for p in small[1:]:
        if p*p > m: break
        if m % p == 0:
            c = chi(int(p)); v *= (p-1)*(p-c)/(p*p-p+c)
            while m % p == 0: m //= p
    if m > 2:
        p = m; c = chi(int(p)); v *= (p-1)*(p-c)/(p*p-p+c)
    return v
rng = np.random.default_rng(5)
out = {}
for lo in [10**4, 10**5, 10**6, 2*10**6]:
    ns = rng.integers(lo, 2*lo if 2*lo <= X else X, 4000)
    rat = np.array([R[n]/(math.pi*C(int(n))*pi_n[n]) for n in ns])
    # parity: power of 2 dividing n? check dependence on n mod 4 and n mod 8
    out[lo] = dict(mean=float(rat.mean()), sd=float(rat.std()), min=float(rat.min()), max=float(rat.max()))
    print(lo, out[lo])
    for res in range(8):
        m = ns % 8 == res
        if m.sum(): print('   n mod 8 =', res, round(float(rat[m].mean()), 4), int(m.sum()))
zero = np.nonzero(R[2:X+1] == 0)[0] + 2
print('n with no representation:', zero[:30], len(zero))
json.dump(dict(C0=C0, blocks={str(k): v for k, v in out.items()}, zeros=[int(z) for z in zero[:40]]), open('dispersion.json', 'w'), indent=1)
np.savez('dispersion.npz', R=R[::97], pi=pi_n[::97])
