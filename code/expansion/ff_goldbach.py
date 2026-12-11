"""Goldbach in F_2[t]: r(f) = #{P irreducible of degree n : f + P irreducible}, f of degree n.
Computed for all f by a Walsh Hadamard (XOR) convolution."""
import numpy as np, sys, time
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 22
def clmul_arr(a, b_arr):
    r = np.zeros_like(b_arr); i = 0
    while a:
        if a & 1: r ^= (b_arr << i)
        a >>= 1; i += 1
    return r
def irreducible_table(n):
    """irr[m] for all m < 2^(n+1) (degree <= n)."""
    irr = np.zeros(1 << (n+1), bool)
    irr[2:] = True  # degree >= 1
    for d in range(1, n//2+1):
        lo, hi = 1 << d, 1 << (d+1)
        primes = np.nonzero(irr[lo:hi])[0] + lo
        for a in primes:
            for e in range(d, n-d+1):  # cofactor degree e >= d
                b = np.arange(1 << e, 1 << (e+1), dtype=np.int64)
                irr[clmul_arr(int(a), b)] = False
    return irr
def wht(v):
    v = v.astype(np.float64).copy(); h = 1; N = len(v)
    while h < N:
        v = v.reshape(-1, 2, h)
        a = v[:, 0, :].copy(); b = v[:, 1, :]
        v[:, 0, :] = a + b; v[:, 1, :] = a - b
        v = v.reshape(N); h *= 2
    return v
def polymod_zero(f, p):
    """does p divide f (ints as F2 polynomials)"""
    dp = p.bit_length()-1
    while f and f.bit_length()-1 >= dp:
        f ^= p << (f.bit_length()-1-dp)
    return f == 0
t0 = time.time()
irr = irreducible_table(NMAX)
counts = [int(irr[1 << d:1 << (d+1)].sum()) for d in range(1, NMAX+1)]
print('irreducible counts', counts, time.time()-t0, flush=True)
res = {}
for n in range(4, NMAX+1):
    N = 1 << n
    A = irr[N:2*N].astype(float)          # P = t^n + p
    B = irr[:N].astype(float)              # Q of degree < n
    Ah, Bh = wht(A), wht(B)
    r = np.rint(wht(Ah*Bh)/N).astype(np.int64)   # r[h], f = t^n + h
    In, Ilow = A.sum(), B.sum()
    # singular series over irreducibles of degree <= n//2 (+ correction factor ignored above)
    f_all = np.arange(N, 2*N, dtype=np.int64)
    S = np.ones(N)
    nbytes = (n >> 3) + 1
    for d in range(1, min(10, max(2, n//2))+1):
        for p in np.nonzero(irr[1 << d:1 << (d+1)])[0] + (1 << d):
            P = float(1 << d); p = int(p)
            def pmod(f):
                while f.bit_length() > d:
                    f ^= p << (f.bit_length()-1-d)
                return f
            rem = np.zeros(N, np.int64)
            for j in range(nbytes):
                T = np.array([pmod(b << (8*j)) for b in range(256)], np.int64)
                rem ^= T[(f_all >> (8*j)) & 255]
            S *= np.where(rem == 0, P/(P-1), P*(P-2)/(P-1)**2)
    Eexp = In*Ilow/N*S
    adm = S > 0   # t(t+1) | f
    ratio = r[adm]/Eexp[adm]
    zeros = int((r[adm] == 0).sum())
    hidx = np.nonzero(adm)[0][np.argmin(ratio)]
    res[n] = dict(n=n, In=In, admissible=int(adm.sum()), zeros=zeros, minratio=float(ratio.min()), argmin=int(N+hidx), sd=float(ratio.std()), mean=float(ratio.mean()), nonadm_max=int(r[~adm].max()))
    print(res[n], round(time.time()-t0, 1), flush=True)
    if n == NMAX:
        np.save('ff_r_%d.npy' % n, r); np.save('ff_S_%d.npy' % n, S); np.save('ff_Ahat_%d.npy' % n, Ah)
import json; json.dump(res, open('ff_results.json', 'w'), indent=1)
