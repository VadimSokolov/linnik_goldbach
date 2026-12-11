"""The Linnik budget measured: the mean value int |S|^2 |T|^2 exactly, against Hardy Littlewood and the sieve bound."""
import numpy as np, math, json
C2 = 0.6601618158468696
out = {}
# singular factor f(d) = prod_{p | 2^d - 1} (p-1)/(p-2) by trial division to 2*10^6
small = np.ones(2_000_001, bool); small[:2] = False
for p in range(2, 1415):
    if small[p]: small[p*p::p] = False
plist = np.nonzero(small)[0][1:]
def f(d):
    m = 2**d - 1; val = 1.0
    for p in plist:
        p = int(p)
        if p*p > m: break
        if m % p == 0:
            val *= (p-1)/(p-2)
            while m % p == 0: m //= p
    if m > 1: val *= (m-1)/(m-2) if m > 2 else 1.0
    return val
fd = {d: f(d) for d in range(1, 121)}
mean_f = np.mean([fd[d] for d in range(1, 121)])
print('f(1..12)', [round(fd[d], 4) for d in range(1, 13)], 'Cesaro mean of f over d<=120:', mean_f)
for e in [20, 22, 24]:
    N = 2**e; J = e
    s = np.ones(N+1, bool); s[:2] = False
    for p in range(2, int(N**.5)+1):
        if s[p]: s[p*p::p] = False
    pr = np.nonzero(s)[0]
    lam = np.zeros(N+1); lam[pr] = np.log(pr)
    for p in pr[pr <= int(N**.5)]:
        q = p*p
        while q <= N: lam[q] += math.log(p); q *= p
    L = 1 << (e+2)
    F = np.fft.rfft(lam, L)
    Rh = np.fft.irfft(np.abs(F)**2, L)          # R(h) = sum_m Lam(m) Lam(m+h), h >= 0 at index h
    total = 0.0; hl = 0.0; ratios = []
    for k in range(1, J+1):
        for k2 in range(1, J+1):
            h = abs(2**k - 2**k2)
            if h >= N: continue
            r = Rh[h]
            total += r
            if h == 0:
                hl += (lam**2).sum()
            else:
                d = abs(k-k2); v = 2**min(k, k2)
                pred = 2*C2*fd[d]*(N-h)    # S(h) for h = 2^min (2^d - 1)
                hl += pred
                if h <= N//2: ratios.append(r/pred)
    diag = J*(lam**2).sum()
    out[e] = dict(N=N, J=J, total_over_NJ2=total/(N*J*J), HL_over_NJ2=hl/(N*J*J), diag_over_NJ2=diag/(N*J*J), max_ratio=float(max(ratios)), mean_ratio=float(np.mean(ratios)), min_ratio=float(min(ratios)))
    print(out[e], flush=True)
json.dump(dict(f={d: fd[d] for d in range(1, 41)}, mean_f=mean_f, res=out), open('linnik_budget.json', 'w'), indent=1)
