"""Goldbach counts twisted by a Dirichlet character, and the zeros of L(s, chi).

M_chi(x) = sum_{m+m'<=x} Lambda(m) Lambda(m') chi(m) = sum_{m<=x} Lambda(m) chi(m) psi(x-m)
Under GRH for chi (real, odd, primitive): M_chi(x) = -2 x^{3/2} Re sum_{gamma>0} x^{i gamma}/(rho(rho+1)) + O(x log^c x)
Characters: chi_{-4} (mod 4) and chi_{-3} (mod 3); zeros computed with mpmath.
Run: python3 goldbach_progressions.py
"""
import os, time, numpy as np, mpmath as mp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); FIG = os.path.join(HERE, "..", "figures")
out = open(os.path.join(HERE, "goldbach_progressions_results.txt"), "w")
def say(*a):
    s = " ".join(str(v) for v in a); print(s); out.write(s + "\n"); out.flush()

mp.mp.dps = 20
CH = {"chi_-4": (4, [0, 1, 0, -1]), "chi_-3": (3, [0, 1, -1])}
TMAX = 110.0
zeros = {}
for name, (q, tab) in CH.items():
    def Z(t):  # completed L on the critical line, real for real primitive odd chi
        s = mp.mpf(0.5) + 1j * t
        v = (q / mp.pi) ** ((s + 1) / 2) * mp.gamma((s + 1) / 2) * mp.dirichlet(s, tab)
        return mp.re(v)
    ts = np.arange(0.5, TMAX, 0.05); vals = [Z(t) for t in ts]
    zs = []
    for a, b, fa, fb in zip(ts[:-1], ts[1:], vals[:-1], vals[1:]):
        if fa * fb < 0:
            zs.append(float(mp.findroot(Z, (a, b), solver="bisect")))
    zeros[name] = np.array(zs)
    say("%s: %d zeros below %g; first five %s" % (name, len(zs), TMAX, ", ".join("%.4f" % z for z in zs[:5])))
np.savez(os.path.join(HERE, "L_zeros.npz"), **zeros)

XMAX = 50_000_000
s = np.ones(XMAX + 1, bool); s[:2] = False
for p in range(2, int(XMAX ** .5) + 1):
    if s[p]: s[p * p::p] = False
P = np.nonzero(s)[0]; Lam = np.zeros(XMAX + 1); Lam[P] = np.log(P)
for p in P[P <= int(XMAX ** .5)]:
    k = p * p
    while k <= XMAX: Lam[k] = np.log(p); k *= p
psi = np.cumsum(Lam)
n = np.arange(XMAX + 1)
xs = np.unique(np.round(np.exp(np.linspace(np.log(1e3), np.log(XMAX), 1600))).astype(np.int64))
res = {}
for name, (q, tab) in CH.items():
    chi = np.array(tab, float)[n % q]
    LC = Lam * chi
    t0 = time.time()
    M = np.array([np.dot(LC[1:x + 1], psi[x - 1::-1][:x]) for x in xs])
    xf = xs.astype(float)
    g = zeros[name]; rho = 0.5 + 1j * g; c = 1 / (rho * (rho + 1))
    Hn = np.array([-2 * np.real(np.sum(np.exp(1j * g * np.log(x)) * c)) for x in xf])
    Mn = M / xf ** 1.5
    sel = xf >= 1e5
    cor = np.corrcoef(Mn[sel], Hn[sel])[0, 1]
    E = (M - Hn * xf ** 1.5) / xf
    say("%s: M on %d points in %.1fs; corr(M/x^1.5, zero sum) on [1e5,5e7] = %.4f; residual/x mean %.3f sd %.3f; share of x with M>0: %.3f"
        % (name, len(xs), time.time() - t0, cor, E[sel].mean(), E[sel].std(), np.mean(M[sel] > 0)))
    for x in (1e5, 1e6, 1e7, 5e7):
        i = np.argmin(abs(xf - x))
        say("   x=%.0e  M/x^1.5=% .5f  zero sum=% .5f" % (xf[i], Mn[i], Hn[i]))
    u = np.log(xf[xf >= 1e4]); y = Mn[xf >= 1e4]
    uu = np.linspace(u.min(), u.max(), 4096); yy = np.interp(uu, u, y); w = np.hanning(len(uu))
    gs = np.linspace(1, 40, 2000)
    amp = np.abs(np.array([np.sum(yy * w * np.exp(-1j * gg * uu)) for gg in gs])) / np.sum(w) * 2
    pk = [gs[i] for i in range(1, len(gs) - 1) if amp[i] > amp[i - 1] and amp[i] > amp[i + 1] and amp[i] > 0.12 * amp.max()]
    say("   spectral peaks: %s" % ", ".join("%.2f" % p for p in pk))
    res[name] = (xf, Mn, Hn, gs, amp)

fig, ax = plt.subplots(2, 2, figsize=(4.6, 4.0))
for j, name in enumerate(CH):
    xf, Mn, Hn, gs, amp = res[name]
    ax[0, j].semilogx(xf, Mn, lw=0.6); ax[0, j].semilogx(xf, Hn, lw=0.6, ls="--")
    ax[0, j].set_title(name.replace("chi_", r"$\chi_{") + "}$", fontsize=8); ax[0, j].tick_params(labelsize=6)
    ax[1, j].plot(gs, amp, lw=0.7)
    for g in zeros[name][zeros[name] < 40]: ax[1, j].axvline(g, color="0.7", lw=0.5, ls=":")
    ax[1, j].tick_params(labelsize=6); ax[1, j].set_xlabel(r"frequency in $\log x$", fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(FIG, "progressions.pdf")); plt.close()
out.close()
