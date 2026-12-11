"""R_1(y) = sum_{n<=y} lambda(n)(1/n - 1/y) - log y - c_1 for d = 9239,
lambda(n) = Lambda(n)(1 - chi_d(n)); c_1 = L'/L(1,chi_d) - gamma - 1 from the Gamma formula.
This R_1 is the Q = 1 remainder of the two scale identity (9.6) in Rubinstein's outline."""
import numpy as np, sys
d = 9239
c1 = -3.47424181543952   # from check_lemma_gamma.py
Y = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
s = np.ones(Y+1, dtype=bool); s[:2] = False
for i in range(2, int(Y**0.5)+1):
    if s[i]: s[i*i::i] = False
P = np.nonzero(s)[0]
sq = np.zeros(d, dtype=np.int8); sq[(np.arange(1, d)**2) % d] = 1
chi = np.where(sq == 1, 1, -1).astype(np.int8); chi[0] = 0
cp = chi[P % d]
ns, ws = [], []
for p, c in zip(P.tolist(), cp.tolist()):
    lp = np.log(p)
    if c == 0:
        q = p
        while q <= Y: ns.append(q); ws.append(lp); q *= p
    elif c == -1:
        q = p
        while q <= Y: ns.append(q); ws.append(2*lp); q *= p*p
ns = np.array(ns, dtype=np.float64); ws = np.array(ws)
o = np.argsort(ns); ns, ws = ns[o], ws[o]
A = np.cumsum(ws/ns); B = np.cumsum(ws)
y = np.exp(np.linspace(np.log(50), np.log(Y), 40000))
k = np.searchsorted(ns, y, side='right')-1
S = np.where(k >= 0, A[np.maximum(k,0)] - B[np.maximum(k,0)]/y, 0.0)
R1 = S - np.log(y) - c1
np.savez('../data/R1_data.npz', y=y, R1=R1)
z = np.sqrt(y)*R1
for lo in [1e3, 1e4, 1e5, 1e6, 1e7]:
    m = y >= lo
    print("y>=%.0e  max sqrt(y)R1 = %.3f  min = %.3f" % (lo, z[m].max(), z[m].min()))
print("inert primes counted:", int((cp == -1).sum()), " split:", int((cp == 1).sum()))
