"""(a) Bombieri Vinogradov and Barban Davenport Halberstam sums computed; (b) the parity barrier measured on N - p."""
import numpy as np, math, json
out = {}
# (a)
for X, Qmax in [(10**6, 3000), (10**7, 1200)]:
    s = np.ones(X+1, bool); s[:2] = False
    for p in range(2, int(X**.5)+1):
        if s[p]: s[p*p::p] = False
    pr = np.nonzero(s)[0]
    lam = np.zeros(X+1); lam[pr] = np.log(pr)
    for p in pr[pr <= int(X**.5)]:
        q = p*p
        while q <= X: lam[q] += math.log(p); q *= p
    n = np.arange(X+1); psi = lam.sum()
    BV = []; BDH = []; cumBV = 0.0; cumBDH = 0.0; rows = []
    for q in range(1, Qmax+1):
        b = np.bincount(n % q, weights=lam, minlength=q)
        units = np.array([math.gcd(a, q) == 1 for a in range(q)])
        phi = units.sum()
        psiq = b[units].sum()
        dev = b[units] - psiq/phi
        cumBV += np.abs(dev).max(); cumBDH += (dev**2).sum()
        if q in (10, 30, 100, 300, 1000, 3000) or q == Qmax:
            rows.append(dict(Q=q, BV_over_x=cumBV/X, BDH_over_QxlogQ=cumBDH/(q*X*math.log(max(q, 2))), BV_over_Qsqrtx=cumBV/(q*math.sqrt(X))))
    out[f'BV_{X}'] = rows; print(X, rows, flush=True)
# (b) parity: survivors of N - p sifted by primes <= z = N^(1/4); classify by Omega
res = []
for e in [20, 22, 24]:
    N = 1 << e
    spf = np.zeros(N+1, np.int32)
    for p in range(2, int(N**.5)+1):
        if spf[p] == 0:
            m = spf[p*p::p]; spf[p*p::p] = np.where(m == 0, p, m)
    isp = (spf == 0); isp[:2] = False
    # Omega by repeated division (vectorised up to 5 steps is enough for survivors)
    pr = np.nonzero(isp)[0]
    for Nn in [N-2, N-4]:
        m = Nn - pr[pr < Nn-1]
        z = int(round(Nn**0.25))
        smallp = pr[pr <= z]
        surv = np.ones(len(m), bool)
        for p in smallp:
            surv &= (m % p != 0)
        ms = m[surv]
        om = np.zeros(len(ms), int); r = ms.copy()
        for _ in range(8):
            f = np.where(spf[r] == 0, r, spf[r]); f = np.where(r > 1, f, 1)
            om += (r > 1); r = np.where(r > 1, r//f, 1)
        cnt = {k: int((om == k).sum()) for k in range(1, 5)}
        lam_sum = int(((-1)**om).sum())
        sieve_pred = len(m)*np.prod(1-1/smallp.astype(float))   # crude Mertens product prediction
        res.append(dict(N=int(Nn), z=z, candidates=int(len(m)), survivors=int(surv.sum()), naive_prediction=float(sieve_pred), Omega=cnt, liouville_sum=lam_sum))
        print(res[-1], flush=True)
out['parity'] = res
json.dump(out, open('bv_parity.json', 'w'), indent=1)
