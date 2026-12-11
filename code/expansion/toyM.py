"""Toy test of the combined ramp R_{q,d} = G + G_{chi_q} - G_{chi_d} - G_{chi_q chi_d} for small q, d."""
import numpy as np, math, json, mpmath as mp
X = 30_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
lam = np.zeros(X+1, np.float64); lam[pr] = np.log(pr)
for p in pr[pr <= int(X**.5)]:
    q = p*p
    while q <= X: lam[q] += math.log(p); q *= p
n = np.arange(X+1, dtype=np.float64)
invn = 1/np.maximum(n, 1); del n
def kron(D, m):
    """Kronecker symbol (D/m) for fundamental discriminant D<0, vectorised via Jacobi for odd primes"""
    return None
def legendre_char(p):
    # chi_{-p} for p = 3 mod 4: the character (-p / n) = (n / p) for odd n; on 2: depends on -p mod 8
    tab = np.array([0] + [1 if pow(a, (p-1)//2, p) == 1 else -1 for a in range(1, p)], np.int8)
    return tab
xs = np.unique(np.round(np.exp(np.linspace(np.log(1e3), np.log(X), 3000))).astype(np.int64))
eg = 0.5772156649015329
def ramp(weights):
    # sum_{r<=x} w(r) (x/r - 1) = x * A(x) - B(x), A = cumsum(w/r), B = cumsum(w)
    A = np.cumsum(weights*invn)[xs]; B = np.cumsum(weights)[xs]
    return xs*A - B
out = {}
G = ramp(lam) - xs*np.log(xs) + (1+eg)*xs
for q, d in [(3, 23), (11, 263), (19, 151)]:
    assert q % 8 == 3 and d % 16 == 7 and (d+1) % q == 0
    def chi(p):
        return legendre_char(p)[(np.arange(X+1) % p)].astype(np.float64)
    cq, cd = chi(q), chi(d); cqd = cq*cd
    vals = {}
    for name, c, D in [('q', cq, q), ('d', cd, d), ('qd', cqd, q*d)]:
        # L'/L(1,chi) via mpmath on the primitive character of conductor D (odd*odd product is even char of conductor qd)
        vals[name] = c
    def LL1(D):
        if D in (q, d): vl = [float(legendre_char(D)[a % D]) for a in range(D)]
        else: vl = [float(legendre_char(q)[a % q]*legendre_char(d)[a % d]) for a in range(D)]
        g0 = sum(vl[a]*(-mp.digamma(mp.mpf(a)/D)) for a in range(1, D) if vl[a] != 0)
        g1 = sum(vl[a]*mp.stieltjes(1, mp.mpf(a)/D) for a in range(1, D) if vl[a] != 0)
        L1 = g0/D; Lp = -(mp.log(D)*g0 + g1)/D
        return float(Lp/L1)
    Gq = ramp(lam*cq) + xs*LL1(q); Gd = ramp(lam*cd) + xs*LL1(d); Gqd = ramp(lam*cqd) + xs*LL1(q*d)
    R = G + Gq - Gd - Gqd
    m = xs >= 1e4
    rn = R[m]/np.sqrt(xs[m])
    res = dict(q=q, d=d, maxR_sqrt=float(rn.max()), minR_sqrt=float(rn.min()), meanR_sqrt=float(rn.mean()),
               G_sqrt=[float((G[m]/np.sqrt(xs[m])).min()), float((G[m]/np.sqrt(xs[m])).max())],
               twist_max=[float(np.abs(T[m]/np.sqrt(xs[m])).max()) for T in (Gq, Gd, Gqd)],
               frac_R_gt_G=float((R[m] > G[m]).mean()))
    out[f'{q},{d}'] = res; print(res, flush=True)
json.dump(out, open('toyM.json', 'w'), indent=1)
np.savez('toyM.npz', xs=xs, G=G)
