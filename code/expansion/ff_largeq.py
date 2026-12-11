"""Goldbach in F_q[t] for fixed degree n and growing q: f monic of degree n = P + Q, P monic prime of degree n,
Q a unit times a monic prime of degree < n. Counts for every f by an n dimensional FFT over (Z/q)^n."""
import numpy as np, itertools, json, math
def polys_monic(q, d):
    """all monic polys of degree d as coefficient arrays (low to high), shape (q^d, d+1)"""
    if d == 0: return np.ones((1, 1), int)
    low = np.array(list(itertools.product(range(q), repeat=d)))[:, ::-1]
    return np.hstack([low, np.ones((len(low), 1), int)])
def mul(a, b, q):
    return np.convolve(a, b) % q
def irreducible_sets(q, n):
    """boolean tables irr[d][index] for monic polys of degree d <= n, index = base q integer of low coefficients"""
    irr = {}
    for d in range(1, n+1):
        irr[d] = np.ones(q**d, bool)
    for d in range(1, n+1):
        for e in range(1, d//2+1):
            A = polys_monic(q, e); B = polys_monic(q, d-e)
            for ia, a in enumerate(A):
                if not irr[e][ia]: continue
                # products a*b for all monic b of degree d-e
                prod = np.array([np.convolve(a, b) % q for b in B])
                idx = (prod[:, :d] * (q**np.arange(d))).sum(1)
                irr[d][idx] = False
    return irr
out = {}
for n in [3, 4]:
    for q in [3, 5, 7, 11, 13, 17, 19, 23]:
        if q**n > 400000: continue
        irr = irreducible_sets(q, n)
        In = int(irr[n].sum())
        # A on (Z/q)^n: low coefficients of monic primes of degree n
        A = irr[n].reshape([q]*n).astype(float)        # index digits: coefficient c_0 is fastest? we used sum c_i q^i -> C order last axis = c_0
        # B: polys of degree < n that are unit * monic prime
        B = np.zeros(q**n)
        for d in range(1, n):
            for u in range(1, q):
                M = polys_monic(q, d)[irr[d]]
                v = (M*u) % q
                v = np.hstack([v, np.zeros((len(v), n-d-1), int)])
                idx = (v[:, :n]*(q**np.arange(n))).sum(1)
                B[idx] = 1
        B = B.reshape([q]*n)
        J = int(B.sum())
        # r(f) for f = t^n + h: sum_p A(p) B(h - p): convolution over (Z/q)^n
        r = np.rint(np.real(np.fft.ifftn(np.fft.fftn(A)*np.fft.fftn(B)))).astype(int).ravel()
        E = In*J/q**n
        ratio = r/E
        out[f'{q},{n}'] = dict(q=q, n=n, In=In, J=J, zeros=int((r == 0).sum()), min=float(ratio.min()), max=float(ratio.max()), sd=float(ratio.std()))
        print(out[f'{q},{n}'], flush=True)
json.dump(out, open('ff_largeq.json', 'w'), indent=1)
