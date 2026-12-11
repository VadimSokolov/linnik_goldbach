"""psiT_chi(N) = sum Lambda(n) chi(n) e^{-n/N} for chi_{-4}, chi_{-3}: tends to -L'/L(0,chi)."""
import numpy as np, os
HERE = os.path.dirname(os.path.abspath(__file__))
X = 30_000_000
s = np.ones(X + 1, bool); s[:2] = False
for p in range(2, int(X ** .5) + 1):
    if s[p]: s[p * p::p] = False
P = np.nonzero(s)[0]; Lam = np.zeros(X + 1); Lam[P] = np.log(P)
for p in P[P <= int(X ** .5)]:
    k = p * p
    while k <= X: Lam[k] = np.log(p); k *= p
n = np.arange(X + 1); nf = n.astype(float)
out = open(os.path.join(HERE, "twisted_smoothed_results.txt"), "w")
for name, q, tab, target in (("chi_-4", 4, [0, 1, 0, -1], -0.7831887854), ("chi_-3", 3, [0, 1, -1], -0.9481988267)):
    LC = Lam * np.array(tab, float)[n % q]
    vals = []
    for N in (1e2, 1e3, 1e4, 1e5, 7.5e5):
        K = int(40 * N)
        vals.append((N, float(np.dot(LC[1:K + 1], np.exp(-nf[1:K + 1] / N)))))
    line = name + ": " + "; ".join("N=%.0e psiT_chi=%.6f" % v for v in vals) + "  (target -L'/L(0) = %.6f)" % target
    print(line); out.write(line + "\n")
out.close()
