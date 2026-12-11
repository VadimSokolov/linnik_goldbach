"""Numerical checks and figures for the chapter
"Linnik: Zeros, Goldbach and the Thorin Property".

Run:  python3 linnik_checks.py
Writes figures/*.pdf and prints every number quoted in the chapter.
"""
import os
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 25
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)


def xi(s):
    s = mp.mpc(s)
    return 0.5 * s * (s - 1) * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)


def Xi(t):
    return xi(mp.mpf(0.5) + 1j * mp.mpf(t))


X0 = mp.re(Xi(0))

# 1. Ratios Xi(t)/Xi(0) used in the product table
print("Xi(t)/Xi(0):", {t: mp.nstr(mp.re(Xi(t)) / X0, 9) for t in (2, 5, 10)})

# 2. Monotone ridge on a grid
sig = [0.5 + 0.025 * k for k in range(21)]
min_ratio, at = mp.inf, None
for i in range(1, 301):
    tau = 0.2 * i
    vals = [abs(xi(s + 1j * tau)) for s in sig]
    for a, b in zip(vals, vals[1:]):
        if a > 0:
            r = b / a
            if r < min_ratio:
                min_ratio, at = r, tau
        if b <= a:
            print("  not increasing at tau", tau)
print("monotone ridge: smallest step ratio", mp.nstr(min_ratio, 8), "at tau", at)

# Figure: slices
plt.figure(figsize=(4.6, 2.8))
ss = np.linspace(0.5, 1.0, 120)
for tau in (10, 14.134725, 20, 30):
    plt.semilogy(ss, [float(abs(xi(s + 1j * tau))) + 1e-30 for s in ss], label=r"$\tau=%g$" % tau)
plt.xlabel(r"$\sigma$"); plt.ylabel(r"$|\xi(\sigma+i\tau)|$")
plt.legend(fontsize=7); plt.tight_layout()
plt.savefig(os.path.join(FIG, "ridge_slices.pdf")); plt.close()

# 3. Signed pair law
def pair_density(x, g, d):
    c, dd = g * g - d * d, 2 * g * d
    return (c * c + dd * dd) / dd * np.exp(-c * x) * np.sin(dd * x)

g, d = 2.0, 0.5
c, dd = g * g - d * d, 2 * g * d
q = mp.e ** (-mp.pi * c / dd)
f = lambda x: (c * c + dd * dd) / dd * mp.e ** (-c * x) * mp.sin(dd * x)
neg = -sum(mp.quad(f, [k * mp.pi / dd, (k + 1) * mp.pi / dd]) for k in range(1, 60, 2))
print("pair law gamma=2 delta=1/2: negative mass", mp.nstr(neg, 10), " q/(1-q) =", mp.nstr(q / (1 - q), 10))
plt.figure(figsize=(4.6, 2.6))
xs = np.linspace(0, 1.6, 600)
for dl in (0.25, 0.5, 1.0):
    plt.plot(xs, pair_density(xs, 2.0, dl), label=r"$\gamma=2,\ \delta=%g$" % dl)
plt.axhline(0, color="k", lw=0.5)
plt.xlabel(r"$x$"); plt.ylabel("density"); plt.legend(fontsize=7); plt.tight_layout()
plt.savefig(os.path.join(FIG, "pair_law.pdf")); plt.close()

# Thorin trace table
for (G, D) in ((14.1347, 0.49), (14.1347, 0.10), (21.0220, 0.25), (100, 0.49), (1000, 0.49), (1000, 0.01)):
    qq = -mp.pi * (G * G - D * D) / (2 * G * D)
    print("  trace gamma=%g delta=%g: log10 negative mass %.2f, angle %.2e"
          % (G, D, float(qq / mp.log(10)), 2 * float(mp.atan(D / G))))

# 4. Laguerre margin by differentiation of log|Xi|
def M(t):
    return -mp.diff(lambda u: mp.log(abs(mp.re(Xi(u)))), t, 2)

print("M(0.5) =", mp.nstr(M(0.5), 6))
zeros = [mp.im(mp.zetazero(k)) for k in range(1, 12)]
for k in range(10):
    a, b = zeros[k] + 0.3, zeros[k + 1] - 0.3
    grid = np.linspace(float(a), float(b), 25)
    vals = [M(t) for t in grid]
    j = int(np.argmin([float(v) for v in vals]))
    lo, hi = grid[max(j - 1, 0)], grid[min(j + 1, len(grid) - 1)]
    tm = mp.findroot(lambda u: mp.diff(M, u), (lo + hi) / 2)
    mm = M(tm)
    print("  gap %d: Mmin %.4f at %.3f, delta_crit %.2f" % (k + 1, float(mm), float(tm), float(mp.sqrt(2 / mm))))

plt.figure(figsize=(4.6, 2.8))
ts = np.linspace(0.5, 60, 700)
ms = []
for t in ts:
    try:
        ms.append(float(M(t)))
    except Exception:
        ms.append(np.nan)
ms = np.array(ms); ms[ms <= 0] = np.nan
plt.semilogy(ts, ms, lw=0.8)
for z in [float(mp.im(mp.zetazero(k))) for k in range(1, 14)]:
    plt.axvline(z, color="0.75", lw=0.5)
plt.ylim(1e-2, 1e4); plt.xlabel(r"$\tau$"); plt.ylabel(r"$M(\tau)$"); plt.tight_layout()
plt.savefig(os.path.join(FIG, "laguerre_margin.pdf")); plt.close()

# 5. Product with N zeros and the de Bruijn Newman velocity law
N = 400
gam = [mp.im(mp.zetazero(k)) for k in range(1, N + 1)]
T = gam[-1]
tail = (mp.log(T / (2 * mp.pi)) + 1) / (2 * mp.pi * T)
for t in (2, 5, 10):
    raw = mp.fprod(1 - t * t / g2 ** 2 for g2 in gam)
    print("product t=%g N=%d raw %s tail corrected %s" % (t, N, mp.nstr(raw, 9), mp.nstr(raw * mp.e ** (-t * t * tail), 9)))
a = [g2 ** 2 for g2 in gam]
for k in range(5):
    s = sum(a[k] / (a[k] - a[j]) for j in range(N) if j != k)
    dadl = mp.mpf(0.5) + 2 * (s - a[k] * tail)
    print("  velocity d gamma_%d / d lambda = %s" % (k + 1, mp.nstr(dadl / (2 * gam[k]), 5)))
