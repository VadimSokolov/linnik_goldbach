"""Fast zeros of primitive Dirichlet L functions mod q on the critical line, |t|<=T, by a vectorized
Euler Maclaurin Hurwitz zeta and the real rotated completed function."""
import numpy as np, math, itertools, json, sys
from scipy.special import loggamma
B2k = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6, -3617/510]
def hurwitz(s, a, N=60, K=8):
    """zeta(s,a) for complex array s and scalar a>0"""
    n = np.arange(N)[:, None]
    out = np.sum((n + a)**(-s[None, :]), axis=0)
    x = N + a
    out = out + x**(1-s)/(s-1) + 0.5*x**(-s)
    fact = 1.0; poch = s.copy()      # s(s+1)...(s+2k-2)
    term_pow = x**(-s-1)
    for k in range(1, K+1):
        fact *= (2*k-1)*(2*k)
        out = out + B2k[k-1]/fact*poch*term_pow
        poch = poch*(s+2*k-1)*(s+2*k)
        term_pow = term_pow/(x*x)
    return out
def _factor(q):
    f = {}; p = 2
    while p*p <= q:
        while q % p == 0: f[p] = f.get(p, 0)+1; q //= p
        p += 1
    if q > 1: f[q] = f.get(q, 0)+1
    return f
def _primroot(m, phi):
    ps = list(_factor(phi))
    for g in range(2, m):
        if math.gcd(g, m) == 1 and all(pow(g, phi//p, m) != 1 for p in ps): return g
def _local_chars(p, e):
    """list of (values on Z/p^e as dict a->value, primitive flag)"""
    m = p**e
    units = [a for a in range(m) if a % p != 0]
    out = []
    if p == 2:
        if e == 1: return [({1: 1.0}, False)]
        if e == 2: return [({1: 1.0, 3: 1.0}, False), ({1: 1.0, 3: -1.0}, True)]
        n = 2**(e-2)
        # a = (-1)^s 5^k
        rep = {}
        for sgn in (0, 1):
            for k in range(n):
                rep[((-1)**sgn*pow(5, k, m)) % m] = (sgn, k)
        for A in (0, 1):
            for Bb in range(n):
                vals = {a: ((-1)**(A*rep[a][0]))*np.exp(2j*np.pi*Bb*rep[a][1]/n) for a in units}
                out.append((vals, Bb % 2 == 1))
        return out
    phi = m - m//p
    g = _primroot(m, phi)
    lg = {}; x = 1
    for k in range(phi): lg[x] = k; x = x*g % m
    for j in range(phi):
        vals = {a: np.exp(2j*np.pi*j*lg[a]/phi) for a in units}
        prim = (j % p != 0) if e >= 2 else (j != 0)
        out.append((vals, prim))
    return out
def chars(q, primitive_only=True):
    f = _factor(q)
    locs = [(p**e, _local_chars(p, e)) for p, e in f.items()]
    out = []
    for combo in itertools.product(*[l[1] for l in locs]):
        if primitive_only and not all(c[1] for c in combo): continue
        vals = np.zeros(q, complex)
        for a in range(1, q):
            if math.gcd(a, q) != 1: continue
            v = 1.0
            for (m, _), (cv, _) in zip(locs, combo): v *= cv[a % m]
            vals[a] = v
        out.append(vals)
    return out
def primitive(vals, q):
    for d in range(1, q):
        if q % d == 0 and all(abs(vals[a]-1) < 1e-9 for a in range(1, q) if math.gcd(a, q) == 1 and (a-1) % d == 0):
            return False
    return True
def Lam(t, vals, q, a):
    s = 0.5 + 1j*np.asarray(t, float)
    L = sum(vals[b]*hurwitz(s, b/q) for b in range(1, q) if vals[b] != 0)*q**(-s)
    lg = (s+a)/2*np.log(q/np.pi) + loggamma((s+a)/2)
    # rescale by exp(pi |t|/4) to avoid underflow
    return L*np.exp(lg + np.pi*np.abs(np.imag(s))/4)
def zeros_of(vals, q, T=30.0, h=0.025):
    a = 0 if abs(vals[q-1]-1) < 1e-9 else 1
    real = bool(np.all(np.abs(vals.imag) < 1e-9))
    t0 = np.array([0.37]); v0 = Lam(t0, vals, q, a)[0]
    # with the rescaling the factor exp(pi|t|/4) is real, so the rotation is unaffected
    eps = v0/np.conj(v0); sq = np.sqrt(eps)
    Z = lambda t: np.real(Lam(t, vals, q, a)/sq)
    ts = np.arange(0 if real else -T, T+1e-12, h)
    z = Z(ts)
    idx = np.nonzero(np.sign(z[:-1])*np.sign(z[1:]) < 0)[0]
    lo, hi = ts[idx], ts[idx+1]; flo = z[idx]
    for _ in range(40):
        mid = (lo+hi)/2; fm = Z(mid)
        left = np.sign(fm) == np.sign(flo)
        lo = np.where(left, mid, lo); flo = np.where(left, fm, flo); hi = np.where(left, hi, mid)
    zz = (lo+hi)/2
    imag_res = float(np.max(np.abs(np.imag(Lam(ts[::50], vals, q, a)/sq))/np.maximum(1e-300, np.abs(Lam(ts[::50], vals, q, a)))))
    return dict(parity=a, real=real, eps=[float(eps.real), float(eps.imag)], zeros=[float(x) for x in zz if (not real) or x > 1e-9], check=imag_res)
if __name__ == '__main__':
    Q = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    res = []
    for q in range(3, Q+1):
        for vals in chars(q):
            if not primitive(vals, q): continue
            r = zeros_of(vals, q); r['q'] = q; r['values'] = [[float(v.real), float(v.imag)] for v in vals]
            res.append(r)
        print(q, sum(1 for r in res if r['q'] == q), flush=True)
        json.dump(res, open('lfamily.json', 'w'))
