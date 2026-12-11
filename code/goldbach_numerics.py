"""Goldbach numerics for the chapter "Linnik: Zeros, Goldbach and the Thorin Property".

Part 1. Averaged count G(x) = sum_{n<=x} psi_2(n) = sum_{m<=x} Lambda(m) psi(x-m), exact,
        against Fujii's formula, and the second order term -2 x log(2 pi).
Part 2. Individual counts psi_2(n), n <= 10^7 even, by FFT, normalised by the
        Hardy Littlewood prediction n S(n), S(n) = 2 C_2 prod_{p | n, p > 2} (p-1)/(p-2).
Run: python3 goldbach_numerics.py   (needs gammas.npy with zeta ordinates; about one minute)
"""
import os, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures"); os.makedirs(FIG, exist_ok=True)
out = open(os.path.join(HERE, "goldbach_results.txt"), "w")
def say(*a):
    s = " ".join(str(v) for v in a); print(s); out.write(s + "\n"); out.flush()

def mangoldt(X):
    s = np.ones(X + 1, bool); s[:2] = False
    for p in range(2, int(X ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    P = np.nonzero(s)[0]
    L = np.zeros(X + 1)
    L[P] = np.log(P)
    for p in P[P <= int(X ** 0.5)]:
        q = p * p
        while q <= X:
            L[q] = np.log(p); q *= p
    return L, P

# ---------------- Part 1
XMAX = 50_000_000
Lam, _ = mangoldt(XMAX)
psi = np.cumsum(Lam)
G = lambda x: float(np.dot(Lam[1:x + 1], psi[x - 1::-1][:x]))
gam = np.load(os.path.join(HERE, "gammas.npy"))
rho = 0.5 + 1j * gam
coef = 1.0 / (rho * (rho + 1))
xs = np.unique(np.round(np.exp(np.linspace(np.log(1e3), np.log(XMAX), 1600))).astype(np.int64))
t0 = time.time()
Gs = np.array([G(int(x)) for x in xs])
say("Part 1: G on %d points in %.1fs, %d zeros" % (len(xs), time.time() - t0, len(gam)))
xf = xs.astype(float)
D = Gs - xf ** 2 / 2
H = np.array([-4.0 * np.real(np.sum(np.exp(1j * gam * np.log(x)) * coef)) for x in xf]) * xf ** 1.5
E = D - H
L2P = 2 * np.log(2 * np.pi)
sel = xf >= 1e5
say("mean of E/x over log x in [1e5,5e7]: %.4f   (-2 log 2pi = %.4f)" % (E[sel].mean() / 1 if False else np.mean(E[sel] / xf[sel]), -L2P))
F = (E + L2P * xf) / xf
say("after removing -2x log 2pi: mean %.4f, sd %.4f, max abs %.4f" % (F[sel].mean(), F[sel].std(), abs(F[sel]).max()))
say("E/x: sd %.4f, max abs %.4f" % ((E[sel] / xf[sel]).std(), abs(E[sel] / xf[sel]).max()))
for x in (1e5, 1e6, 1e7, 5e7):
    i = np.argmin(abs(xf - x))
    say("  x=%.0e  E/x=%.3f  (E+2x log2pi)/x=%.3f" % (xf[i], E[i] / xf[i], F[i]))
plt.figure(figsize=(4.6, 2.5))
plt.semilogx(xf[xf >= 1e4], E[xf >= 1e4] / xf[xf >= 1e4], lw=0.6)
plt.axhline(-L2P, color="k", ls="--", lw=0.8, label=r"$-2\log 2\pi$")
plt.xlabel(r"$x$"); plt.ylabel(r"$E(x)/x$"); plt.legend(fontsize=7); plt.tight_layout()
plt.savefig(os.path.join(FIG, "second_order.pdf")); plt.close()

# spectrum figure (zeros from Goldbach counts)
s4 = xf >= 1e4
u = np.log(xf[s4]); y = D[s4] / xf[s4] ** 1.5
uu = np.linspace(u.min(), u.max(), 4096); yy = np.interp(uu, u, y); w = np.hanning(len(uu))
gs = np.linspace(1, 45, 2000)
amp = np.abs(np.array([np.sum(yy * w * np.exp(-1j * g * uu)) for g in gs])) / np.sum(w) * 2
pk = [gs[i] for i in range(1, len(gs) - 1) if amp[i] > amp[i - 1] and amp[i] > amp[i + 1] and amp[i] > 0.15 * amp.max()]
say("spectral peaks:", ", ".join("%.2f" % p for p in pk))
plt.figure(figsize=(4.6, 2.5))
plt.plot(gs, amp, lw=0.8)
for g in gam[gam < 45]:
    plt.axvline(g, color="0.7", lw=0.5, ls=":")
plt.xlabel(r"frequency in $\log x$"); plt.ylabel("amplitude"); plt.tight_layout()
plt.savefig(os.path.join(FIG, "goldbach_spectrum.pdf")); plt.close()
plt.figure(figsize=(4.6, 2.6))
plt.semilogx(xf, D / xf ** 1.5, lw=0.8, label=r"$(G(x)-x^2/2)/x^{3/2}$")
plt.semilogx(xf, H / xf ** 1.5, lw=0.8, ls="--", label="zero sum, %d zeros" % len(gam))
plt.xlabel(r"$x$"); plt.legend(fontsize=7); plt.tight_layout()
plt.savefig(os.path.join(FIG, "fujii_fit.pdf")); plt.close()
say("corr(D, H)/x^1.5 on [1e5,5e7]: %.4f" % np.corrcoef(D[sel] / xf[sel] ** 1.5, H[sel] / xf[sel] ** 1.5)[0, 1])
del psi

# ---------------- Part 2
N2 = 10_000_000
L2 = Lam[:N2 + 1].copy()
del Lam
t0 = time.time()
n_fft = 1 << int(np.ceil(np.log2(2 * N2 + 2)))
f = np.fft.rfft(L2, n_fft)
psi2 = np.fft.irfft(f * f, n_fft)[:N2 + 1]
say("Part 2: psi_2 to %d by FFT in %.1fs" % (N2, time.time() - t0))
C2 = 0.6601618158468696
ev = np.arange(0, N2 + 1, 2)
S = np.full(len(ev), 2 * C2)
_, P = mangoldt(N2)
for p in P[1:]:
    if p > N2 // 2:
        break
    S[p::p] *= (p - 1) / (p - 2)      # index j <-> n = 2j, p | n iff p | j
ev[0] = 1
ratio = psi2[ev] / (ev * S)
ev[0] = 0
for lo in (10**4, 10**5, 10**6):
    m = ev >= lo
    i = np.argmin(ratio[m])
    say("  n in [%.0e,1e7]: min psi2/(n S) = %.4f at n=%d, mean %.4f, 0.1%% quantile %.4f"
        % (lo, ratio[m][i], ev[m][i], ratio[m].mean(), np.quantile(ratio[m], 0.001)))
# worst and typical relative deviation in dyadic blocks, and a power law fit
Xs, worst, sdv = [], [], []
X = 2**12
while 2 * X <= N2:
    b = (ev >= X) & (ev < 2 * X)
    Xs.append(X); worst.append(np.max(abs(ratio[b] - 1))); sdv.append(np.std(ratio[b])); X *= 2
Xs, worst, sdv = map(np.array, (Xs, worst, sdv))
for X, a, b in zip(Xs, worst, sdv):
    say("  block [%8d,%8d): worst |ratio-1| %.4f  sd %.5f" % (X, 2 * X, a, b))
cw = np.polyfit(np.log(Xs), np.log(worst), 1); cs = np.polyfit(np.log(Xs), np.log(sdv), 1)
say("  fit worst ~ %.3f X^(%.3f);  sd ~ %.3f X^(%.3f)" % (np.exp(cw[1]), cw[0], np.exp(cs[1]), cs[0]))
m = ev >= 10**4
idx = np.unique(np.round(np.logspace(4, 7, 40000)).astype(int) // 2)
idx = idx[(idx < len(ev)) & (ev[idx] >= 10**4)]
plt.figure(figsize=(4.6, 2.6))
plt.semilogx(ev[idx], ratio[idx], ",", alpha=0.5)
plt.axhline(1, color="k", lw=0.5)
plt.xlabel(r"$n$"); plt.ylabel(r"$\psi_2(n)/(n\,\mathfrak{S}(n))$"); plt.tight_layout()
plt.savefig(os.path.join(FIG, "comet.pdf")); plt.close()
out.close()
