"""Empirical Linnik K: compare the trivial minor arc bound int_m |S|^2 |T|^K with the representation numbers R_K(n)."""
import numpy as np, math, json
import sys
e = int(sys.argv[1]) if len(sys.argv) > 1 else 20; N = 1 << e; J = e
s = np.ones(N+1, bool); s[:2] = False
for p in range(2, int(N**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
w = np.zeros(N+1); w[pr] = np.log(pr)
G = 1 << (e+3)
a = np.zeros(G); a[:N+1] = w
S = np.fft.ifft(a)*G
alpha = np.arange(G)/G
T = np.zeros(G, complex)
for k in range(1, J+1):
    T += np.exp(2j*np.pi*((2**k*np.arange(G)) % G)/G)
absS2 = np.abs(S)**2; absT = np.abs(T)
nn = np.arange(N//2, N+1, 2)
out = {}
for P in ([16, 64, 256] if e == 20 else [64]):
    Q = N/P
    mask = np.zeros(G, bool)
    for q in range(1, P+1):
        for aa in range(q):
            if math.gcd(aa, q) != 1: continue
            c = aa/q; wd = 1/(q*Q)
            ii = np.arange(int(math.floor((c-wd)*G)), int(math.ceil((c+wd)*G))+1) % G
            mask[ii] = True
    for K in (range(0, 9) if e == 20 else range(0, 5)):
        minor = float(np.mean(absS2[~mask]*absT[~mask]**K))
        RK = np.real(np.fft.fft(S*S*T**K))/G   # R_K(n) = int S^2 T^K e(-n alpha)
        Rmin = float(RK[nn].min()); Rmean = float(RK[nn].mean())
        out[f'{P},{K}'] = dict(P=P, K=K, minor=minor, Rmin=Rmin, Rmean=Rmean, ratio=minor/Rmin, lam=float(absT[~mask].max()/J))
        print(out[f'{P},{K}'], flush=True)
json.dump(out, open(f"empirical_K_{e}.json", "w"), indent=1)
