"""The binary Chebyshev identity sum_{a+b=n} log a log b = sum_{d,e} Lam(d) Lam(e) N_{d,e}(n), split by divisor sizes."""
import numpy as np, math, json
out = []
for n in [2**18, 2**18-2, 2**20, 2**20-2, 2**22]:
    spf = np.zeros(n+1, np.int64)
    for p in range(2, int(n**.5)+1):
        if spf[p] == 0:
            m = spf[p*p::p]; spf[p*p::p] = np.where(m == 0, p, m)
    isp = spf == 0; isp[:2] = False; spf[isp] = np.nonzero(isp)[0]
    a = np.arange(1, n)
    logs = np.log(a.astype(float))
    T = float(np.sum(logs*np.log((n-a).astype(float))))
    # f_E(m) = sum_{e | m, e <= E} Lam(e) : log of E-smooth part with prime powers <= E
    def fsmooth(m, E):
        m = m.copy(); val = np.zeros(len(m))
        while True:
            act = m > 1
            if not act.any(): break
            p = spf[m]; p = np.where(act, p, 1)
            # count multiplicity of p in m, and add log p for each power p^k <= E
            k = np.zeros(len(m), int); mm = m.copy()
            while True:
                div = act & (mm % np.maximum(p, 1) == 0) & (p > 1)
                if not div.any(): break
                k += div; mm = np.where(div, mm//np.maximum(p, 1), mm)
            # number of powers p^j <= E with j <= k
            lp = np.log(np.maximum(p, 2).astype(float))
            jmax = np.where(p > 1, np.floor(np.log(E)/lp + 1e-12), 0)
            val += np.where(act, np.minimum(k, jmax)*lp, 0)
            m = np.where(act, mm, 1)
        return val
    lam = np.zeros(n+1)
    pp = np.nonzero(isp)[0]
    lam[pp] = np.log(pp)
    for p in pp[pp <= int(n**.5)]:
        q = p*p
        while q <= n: lam[q] += math.log(p); q *= p
    psi2 = float(np.sum(lam[a]*lam[n-a]))
    row = dict(n=n, T=T, psi2=psi2, goldbach_share=psi2/T)
    for theta in [0.25, 0.5, 0.75]:
        D = n**theta
        fa = fsmooth(a, D); fb = fsmooth(n-a, D)
        row[f'small_{theta}'] = float(np.sum(fa*fb))/T    # pairs d,e <= D
    out.append(row); print(row, flush=True)
json.dump(out, open('chebyshev_binary.json', 'w'), indent=1)
