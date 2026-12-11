"""Zeros of all primitive Dirichlet L functions mod q <= 30 up to height T=30 (both signs)."""
import mpmath as mp, numpy as np, json, math, itertools
mp.mp.dps = 20
T = 30.0
def chars(q):
    """all Dirichlet characters mod q as value lists, via generators of (Z/q)^*"""
    units = [a for a in range(1, q) if math.gcd(a, q) == 1]
    # brute force: characters are homomorphisms; build from a basis using sympy
    # decompose group: use discrete logs over a generating set found greedily
    gens = []; sub = {1}
    order = lambda a: next(k for k in range(1, q+1) if pow(a, k, q) == 1)
    while len(sub) < len(units):
        best = max((a for a in units if a not in sub), key=lambda a: len({(x*pow(a, k, q)) % q for x in sub for k in range(order(a))}))
        gens.append(best)
        sub = {(x*pow(best, k, q)) % q for x in sub for k in range(order(best))}
    ords = [order(gq) for gq in gens]
    # each unit as exponent vector (search)
    rep = {}
    for ex in itertools.product(*[range(o) for o in ords]):
        v = 1
        for gq, e in zip(gens, ex): v = v*pow(gq, e, q) % q
        rep.setdefault(v, ex)
    out = []
    for c in itertools.product(*[range(o) for o in ords]):
        vals = [0j]*q
        for a in units:
            ph = sum(ci*ei/oi for ci, ei, oi in zip(c, rep[a], ords))
            vals[a] = complex(mp.expjpi(2*ph))
        out.append(vals)
    return out
def primitive(vals, q):
    for d in range(1, q):
        if q % d == 0 and d < q:
            # induced from mod d iff chi(a)=1 whenever a = 1 mod d, gcd(a,q)=1
            if all(abs(vals[a]-1) < 1e-9 for a in range(1, q) if math.gcd(a, q) == 1 and (a - 1) % d == 0):
                return False
    return True
def work(q):
    res = []
    for vals in chars(q):
        if not primitive(vals, q): continue
        a = 0 if abs(vals[q-1]-1) < 1e-9 else 1
        real = all(abs(v.imag) < 1e-9 for v in vals)
        Lf = lambda s: mp.dirichlet(s, vals)
        Lam = lambda t: (mp.mpf(q)/mp.pi)**((mp.mpf(0.5)+1j*t+a)/2)*mp.gamma((mp.mpf(0.5)+1j*t+a)/2)*Lf(mp.mpf(0.5)+1j*t)
        v0 = Lam(mp.mpf('0.37'))
        eps = v0/mp.conj(v0)
        sq = mp.sqrt(eps)
        Z = lambda t: mp.re(Lam(t)/sq)
        ts = np.arange(-T, T+1e-9, 0.04) if not real else np.arange(0.0, T+1e-9, 0.04)
        zs = [float(Z(mp.mpf(t))) for t in ts]
        zeros = []
        for i in range(len(ts)-1):
            if zs[i] == 0 or zs[i]*zs[i+1] < 0:
                try:
                    zeros.append(float(mp.findroot(lambda t: Z(t), (ts[i], ts[i+1]), solver='anderson')))
                except Exception:
                    zeros.append(float((ts[i]+ts[i+1])/2))
        if real: zeros = sorted(set([round(z, 8) for z in zeros if z > 1e-6]))
        res.append(dict(q=q, parity=a, real=real, eps=[float(mp.re(eps)), float(mp.im(eps))], zeros=zeros, values=[[v.real, v.imag] for v in vals]))
        print(q, a, real, len(zeros), zeros[:3], flush=True)
    return res
if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(2) as P:
        out = P.map(work, list(range(31, 2, -1)), chunksize=1)
    res = [r for rr in out for r in rr]
    json.dump(res, open('lfamily.json', 'w'))
