"""The exponentially smoothed circle method over Z, computed: S(alpha) = sum Lambda(n) e^{-n/N} e(n alpha),
major arcs |alpha - a/q| <= 1/(q Q) with q <= P, and the minor arc barrier measured."""
import numpy as np, math, json
N = 2**18
M = 30*N
s = np.ones(M+1, bool); s[:2] = False
for p in range(2, int(M**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
lam = np.zeros(M+1); lam[pr] = np.log(pr)
for p in pr[pr <= int(M**.5)]:
    q = p*p
    while q <= M: lam[q] += math.log(p); q *= p
w = lam*np.exp(-np.arange(M+1)/N)
K = 1 << 23                      # alpha grid j/K
a = np.zeros(K); idx = np.arange(M+1) % K
np.add.at(a, idx, w)              # aliasing negligible: e^{-K/N} = e^{-32}
Sa = np.fft.ifft(a)*K            # S(j/K) = sum_n w_n e(n j/K)
alpha = np.arange(K)/K
absS2 = np.abs(Sa)**2
total = absS2.mean()             # = sum w_n^2
print('Parseval sum w^2 =', (w**2).sum(), 'mean |S|^2', total, 'N log N / 2 =', N*math.log(N)/2)
# psi2(n) e^{-n/N} = int S^2 e(-n alpha)
S2 = Sa**2
def coeffs(mask):
    c = np.fft.fft(S2*mask)/K     # sum_j S^2(j/K) e(-n j /K)/K
    return np.real(c)
nn = np.arange(N//2, 2*N, 2)     # even n
L2 = math.log(2)
# exact psi2 by convolution
psi2 = np.real(np.fft.irfft(np.fft.rfft(lam[:2*N+1], 1 << 21)**2, 1 << 21))[:2*N+1]
C2 = 0.6601618158468696
def sing(n):
    S = 2*C2; m = n
    p = 3
    while m % 2 == 0: m //= 2
    for p in pr[1:]:
        if p*p > m: break
        if m % p == 0:
            S *= (p-1)/(p-2)
            while m % p == 0: m //= p
    if m > 2: S *= (m-1)/(m-2)
    return S
Sn = np.array([sing(int(n)) for n in nn])
res = {}
for P in [1, 2, 4, 8, 16, 32, 64, 128, 256]:
    Q = N/P                      # arcs of width 1/(q Q) = P/(q N)
    mask = np.zeros(K, bool)
    for q in range(1, P+1):
        for aa in range(q):
            if math.gcd(aa, q) != 1: continue
            c = aa/q; wdt = 1/(q*Q)
            lo = int(math.floor((c-wdt)*K)); hi = int(math.ceil((c+wdt)*K))
            ii = np.arange(lo, hi+1) % K
            mask[ii] = True
    meas = mask.mean()
    rM = coeffs(mask.astype(float))[nn % K]*np.exp(nn/N)
    err = (psi2[nn] - rM)/(nn*Sn)
    minorL2 = absS2[~mask].mean()          # = int_m |S|^2
    main = (nn*Sn*np.exp(-nn/N)).mean()      # typical size of psi2(n) e^{-n/N}
    res[P] = dict(P=P, measure=float(meas), max_rel_err=float(np.abs(err).max()), sd_rel_err=float(err.std()), minor_L2=float(minorL2), main=float(main), ratio=float(minorL2/main), min_major=float((rM/(nn*Sn)).min()))
    print(res[P], flush=True)
json.dump(dict(N=N, sum_w2=float((w**2).sum()), res=res), open('circle_Z.json', 'w'), indent=1)
np.save('circle_Z_absS.npy', np.abs(Sa[:K//2:16]))

# principal part only on the major arcs M_64
P = 64; Q = N/P
Sp = np.zeros(K, complex); mask = np.zeros(K, bool)
for q in range(1, P+1):
    mu = 0
    m = q; mu = 1; p = 2
    while p*p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: mu = 0; break
            mu = -mu
        p += 1
    if mu != 0 and m > 1: mu = -mu
    phi = sum(1 for b in range(1, q+1) if math.gcd(b, q) == 1)
    for aa in range(q):
        if math.gcd(aa, q) != 1: continue
        c = aa/q; wdt = 1/(q*Q)
        lo = int(math.floor((c-wdt)*K)); hi = int(math.ceil((c+wdt)*K))
        jj = np.arange(lo, hi+1); ii = jj % K
        beta = jj/K - c
        z = 1/N - 2j*np.pi*beta
        Sp[ii] += mu/phi/z*(~mask[ii])
        mask[ii] = True
rM = coeffs(mask.astype(float))[nn % K]*np.exp(nn/N)
c2 = np.fft.fft(Sp**2)/K
rP = np.real(c2)[nn % K]*np.exp(nn/N)
d = (rP - rM)/(nn*Sn)
print('principal part vs exact on M_64: max', np.abs(d).max(), 'sd', d.std(), 'principal vs psi2 max', np.abs((psi2[nn]-rP)/(nn*Sn)).max())
json.dump(dict(max=float(np.abs(d).max()), sd=float(d.std()), vs_psi2=float(np.abs((psi2[nn]-rP)/(nn*Sn)).max())), open('circle_Z_principal.json', 'w'))
