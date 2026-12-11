"""Shape of the normalized Goldbach deviations in the block [2^23, 2^24) intersected with n <= 3e7."""
import numpy as np, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "..", "figures")
N2 = 30_000_000
s = np.ones(N2 + 1, bool); s[:2] = False
for p in range(2, int(N2 ** .5) + 1):
    if s[p]: s[p * p::p] = False
P = np.nonzero(s)[0]; Lam = np.zeros(N2 + 1); Lam[P] = np.log(P)
for p in P[P <= int(N2 ** .5)]:
    q = p * p
    while q <= N2: Lam[q] = np.log(p); q *= p
nf = 1 << int(np.ceil(np.log2(2 * N2 + 2)))
f = np.fft.rfft(Lam, nf); psi2 = np.fft.irfft(f * f, nf)[:N2 + 1]; del f
C2 = 0.6601618158468696
ev = np.arange(0, N2 + 1, 2); S = np.full(len(ev), 2 * C2)
for p in P[1:]:
    if p > N2 // 2: break
    S[p::p] *= (p - 1) / (p - 2)
out = open(os.path.join(HERE, "goldbach_tails_results.txt"), "w")
for lo, hi in ((2**20, 2**21), (2**23, 2**24), (2**24, N2)):
    b = (ev >= lo) & (ev < hi)
    z = (psi2[ev[b]] - ev[b] * S[b]) / (ev[b] * S[b])
    # normalize by a local sd that scales like n^{-0.36}
    zz = z / np.std(z)
    line = "block [%d,%d): n=%d skew %.3f excess kurtosis %.3f  min z %.2f  max z %.2f  P(z<-4) %.2e (normal %.2e)" % (
        lo, hi, b.sum(), stats.skew(zz), stats.kurtosis(zz), zz.min(), zz.max(), np.mean(zz < -4), stats.norm.cdf(-4))
    print(line); out.write(line + "\n")
plt.figure(figsize=(4.6, 2.6))
plt.hist(zz, bins=200, density=True, alpha=0.7)
xx = np.linspace(-6, 6, 400); plt.plot(xx, stats.norm.pdf(xx), "k", lw=0.8)
plt.yscale("log"); plt.ylim(1e-6, 1); plt.xlabel("standardized deviation"); plt.tight_layout()
plt.savefig(os.path.join(FIG, "tails.pdf")); plt.close()
out.close()
