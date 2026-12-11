"""Major arcs in F_2[t]: large Walsh coefficients of the irreducibles of degree n are the low linear complexity characters."""
import numpy as np, json
n = 23; N = 1 << n
Ah = np.load('ff_Ahat_%d.npy' % n)
In = Ah[0]
def bm(bits):
    """Berlekamp Massey over F_2: returns (L, connection polynomial as int)."""
    C, B = 1, 1; L, m = 0, 1
    for i, s in enumerate(bits):
        d = s
        for j in range(1, L+1):
            d ^= ((C >> j) & 1) & bits[i-j]
        if d == 0:
            m += 1
        elif 2*L <= i:
            T = C; C ^= B << m; L = i+1-L; B = T; m = 1
        else:
            C ^= B << m; m += 1
    return L, C
def phi(g):
    """Euler phi of F_2 polynomial g by trial factorization."""
    def pmod(a, b):
        db = b.bit_length()-1
        while a and a.bit_length()-1 >= db: a ^= b << (a.bit_length()-1-db)
        return a
    res = 1; f = g; p = 2
    while f.bit_length() > 1:
        while p <= f and (p.bit_length()-1) <= (f.bit_length()-1):
            if pmod(f, p) == 0: break
            p += 1
        e = 0
        while f.bit_length() > 1 and pmod(f, p) == 0:
            # divide
            q = 0; a = f; dp = p.bit_length()-1
            while a and a.bit_length()-1 >= dp:
                sh = a.bit_length()-1-dp; q ^= 1 << sh; a ^= p << sh
            f = q; e += 1
        P = 1 << (p.bit_length()-1)
        res *= (P-1)*P**(e-1); squarefree = (e == 1)
        if e > 1: return res, False
        p += 1
    return res, True
idx = np.argsort(-np.abs(Ah))[:60]
rows = []
for u in idx:
    u = int(u)
    bits = [(u >> i) & 1 for i in range(n)][::-1]   # coefficient of t^{n-1} first
    L, C = bm(bits)
    # connection polynomial C(x)=1+c1 x+...; denominator g is its reciprocal of degree L
    g = int(bin(C)[2:].zfill(L+1)[::-1], 2) if C else 1
    ph, sf = phi(g) if g > 1 else (1, True)
    rows.append(dict(u=u, value=float(Ah[u]), ratio=float(abs(Ah[u])/In), L=L, g=g, phi=ph, pred=1/ph))
for r in rows[:25]:
    print(r)
rest = np.sort(np.abs(Ah))[::-1]
print('In', In, 'sqrt(2^n)', np.sqrt(N), 'largest nonzero-L values', rest[:5])
# distribution of linear complexity among top 1000 vs all
top = np.argsort(-np.abs(Ah))[:2000]
Ls = [bm([(int(u) >> i) & 1 for i in range(n)][::-1])[0] for u in top]
print('linear complexity of top 2000:', np.bincount(Ls))
# minor arc maximum: max |Ah| over u with L > n/2 - 3
mask_vals = []
rng = np.random.default_rng(1)
samp = rng.integers(1, N, 20000)
mx = 0
for u in np.argsort(-np.abs(Ah))[:20000]:
    L = bm([(int(u) >> i) & 1 for i in range(n)][::-1])[0]
    if L >= 8:
        mx = abs(Ah[u]); umx = int(u); Lmx = L; break
print('largest coefficient with linear complexity >= 8:', mx, 'L', Lmx, 'ratio to 2^{n/2}', mx/np.sqrt(N))
json.dump(dict(rows=rows[:25], In=float(In), minor_max=float(mx), minor_L=Lmx, top_L_hist=np.bincount(Ls).tolist()), open('ff_spectrum.json', 'w'), indent=1)

# pair u with u^1 (irreducibles other than t have constant term 1), take the lower complexity
def Lstar(u):
    return min(bm([(u >> i) & 1 for i in range(n)][::-1])[0], bm([((u ^ 1) >> i) & 1 for i in range(n)][::-1])[0])
order = np.argsort(-np.abs(Ah))
hist = {}; first_minor = None; table = []
for u in order[:40000]:
    u = int(u); L = Lstar(u); v = abs(Ah[u])/In
    hist.setdefault(L, []).append(v)
    if first_minor is None and L >= 6:
        first_minor = (u, L, float(abs(Ah[u])), float(abs(Ah[u])/np.sqrt(N)))
for L in sorted(hist):
    print('L*', L, 'count', len(hist[L]), 'max ratio', max(hist[L]))
print('largest coefficient with L* >= 6:', first_minor, 'value/I_n', first_minor[2]/In)
# overall bound over ALL u with L*>=6 : scan full spectrum below threshold
thr = first_minor[2]
cand = np.nonzero(np.abs(Ah) >= thr)[0]
print('number of u with |Ah| >= that value', len(cand))
json.dump(dict(first_minor=first_minor, hist={int(k): [len(v), max(v)] for k, v in hist.items()}), open('ff_spectrum2.json', 'w'), indent=1)
