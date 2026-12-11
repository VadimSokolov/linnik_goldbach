"""Extra Goldbach computations for the book.

Part A. Variance law: psi_2(n) - n S(n) against the diagonal variance V(n) = sum Lambda(m)^2 Lambda(n-m)^2,
        and the comet table extended to 3e7.
Part B. Chen type counts: r(n) = #{p : n-p prime}, rC(n) = #{p : n-p prime or a product of two primes}.
Part C. Smoothed count F(N) = sum psi_2(n) e^{-n/N} = psiT(N)^2, psiT(N) = sum Lambda(n) e^{-n/N}.
Run: python3 goldbach_extra.py
"""
import os, time, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "..", "figures")
out = open(os.path.join(HERE, "goldbach_extra_results.txt"), "w")
def say(*a):
    s = " ".join(str(v) for v in a); print(s); out.write(s + "\n"); out.flush()

def sieve(X):
    s = np.ones(X + 1, bool); s[:2] = False
    for p in range(2, int(X ** .5) + 1):
        if s[p]: s[p * p::p] = False
    return s

N2 = 30_000_000
isp = sieve(N2); P = np.nonzero(isp)[0]
Lam = np.zeros(N2 + 1); Lam[P] = np.log(P)
for p in P[P <= int(N2 ** .5)]:
    q = p * p
    while q <= N2: Lam[q] = np.log(p); q *= p
nf = 1 << int(np.ceil(np.log2(2 * N2 + 2)))
t0 = time.time()
f = np.fft.rfft(Lam, nf); psi2 = np.fft.irfft(f * f, nf)[:N2 + 1]; del f
f = np.fft.rfft(Lam ** 2, nf); V = np.fft.irfft(f * f, nf)[:N2 + 1]; del f
say("Part A: FFTs to %d in %.1fs" % (N2, time.time() - t0))
C2 = 0.6601618158468696
ev = np.arange(0, N2 + 1, 2); S = np.full(len(ev), 2 * C2)
for p in P[1:]:
    if p > N2 // 2: break
    S[p::p] *= (p - 1) / (p - 2)
evs = ev.copy(); evs[0] = 1
dev = psi2[ev] - evs * S; ratio = psi2[ev] / (evs * S)
X = 2 ** 12; rows = []
while 2 * X <= N2:
    b = (ev >= X) & (ev < 2 * X)
    rows.append((X, np.max(abs(ratio[b] - 1)), np.std(ratio[b]), np.mean(dev[b] ** 2) / np.mean(2 * V[ev[b]]), np.min(ratio[b])))
    X *= 2
for r in rows:
    say("  block 2^%d: worst %.4f sd %.5f  mean dev^2 / mean 2V = %.4f  min ratio %.4f" % (int(np.log2(r[0])), r[1], r[2], r[3], r[4]))
Xs = np.array([r[0] for r in rows]); wv = np.array([r[1] for r in rows]); sv = np.array([r[2] for r in rows])
cw = np.polyfit(np.log(Xs), np.log(wv), 1); cs = np.polyfit(np.log(Xs), np.log(sv), 1)
say("  fits: worst %.3f X^%.3f ; sd %.3f X^%.3f" % (np.exp(cw[1]), cw[0], np.exp(cs[1]), cs[0]))
# model sd: sqrt(2V)/(nS) averaged in block
for r in rows[-4:]:
    X = r[0]; b = (ev >= X) & (ev < 2 * X)
    model = np.sqrt(np.mean(((2 * V[ev[b]]) / (ev[b] * S[b]) ** 2)))
    say("  block 2^%d: observed sd %.5f   diagonal model %.5f" % (int(np.log2(X)), r[2], model))
m = ev >= 10 ** 6
say("  min ratio on [1e6,3e7]: %.4f at n=%d" % (ratio[m].min(), ev[m][np.argmin(ratio[m])]))
del psi2, V, Lam
# figure: variance law
plt.figure(figsize=(4.6, 2.5))
plt.semilogx(Xs, [r[3] for r in rows], "o-", ms=3, lw=0.8)
plt.axhline(1, color="k", lw=0.5, ls=":")
plt.xlabel(r"block start $X$"); plt.ylabel("variance ratio"); plt.tight_layout()
plt.savefig(os.path.join(FIG, "variance_law.pdf")); plt.close()

# Part B: Chen counts to 1e7
N3 = 10_000_000
isp3 = isp[:N3 + 1]
spf = np.zeros(N3 + 1, np.int64)
for p in P[P <= int(N3 ** .5)]:
    blk = spf[p * p::p]; blk[blk == 0] = p; spf[p * p::p] = blk
comp = (~isp3) & (np.arange(N3 + 1) >= 4)
semi = np.zeros(N3 + 1, bool)
idx = np.nonzero(comp)[0]
semi[idx] = isp3[idx // spf[idx]]
A = isp3.astype(float); B = (isp3 | semi).astype(float)
nf3 = 1 << int(np.ceil(np.log2(2 * N3 + 2)))
fa = np.fft.rfft(A, nf3)
r = np.rint(np.fft.irfft(fa * fa, nf3)[:N3 + 1])
rc = np.rint(np.fft.irfft(fa * np.fft.rfft(B, nf3), nf3)[:N3 + 1])
e3 = np.arange(6, N3 + 1, 2)
say("Part B: even 6<=n<=1e7: min r(n) = %d (all positive: %s); min Chen count %d" % (r[e3].min(), bool(r[e3].min() > 0), rc[e3].min()))
for lo, hi in ((10**4, 2 * 10**4), (10**5, 2 * 10**5), (10**6, 2 * 10**6), (5 * 10**6, 10**7)):
    b = (e3 >= lo) & (e3 < hi)
    q = rc[e3[b]] / r[e3[b]]
    say("  n in [%.0e,%.0e): mean Chen/Goldbach ratio %.3f, min %.3f, max %.3f, log log n = %.3f" % (lo, hi, q.mean(), q.min(), q.max(), np.log(np.log(lo))))

# Part C: smoothed counts; psiT(N) for N up to 7.5e5 using Lambda to 3e7 (e^{-40} cutoff)
Lam = np.zeros(N2 + 1); Lam[P] = np.log(P)
for p in P[P <= int(N2 ** .5)]:
    q = p * p
    while q <= N2: Lam[q] = np.log(p); q *= p
n = np.arange(N2 + 1, dtype=float)
Ns = np.unique(np.round(np.exp(np.linspace(np.log(100), np.log(N2 / 40), 120))))
res = []
for N in Ns:
    K = int(40 * N)
    pt = np.dot(Lam[1:K + 1], np.exp(-n[1:K + 1] / N))
    res.append(pt - N + np.log(2 * np.pi))
res = np.array(res)
say("Part C: max |psiT(N) - N + log 2pi| over N in [100, %.1e]: %.3e ; at N >= 1e4: %.3e" % (N2 / 40, abs(res).max(), abs(res[Ns >= 1e4]).max()))
say("  F(N) - N^2 + 2N log 2pi = (psiT-N)^2 + 2N(psiT - N + log 2pi): max |second term| for N>=1e4: %.3e" % abs(2 * Ns[Ns >= 1e4] * res[Ns >= 1e4]).max())
out.close()
