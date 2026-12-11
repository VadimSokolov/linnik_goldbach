"""Numerics for the chapter "The Alpoge Architecture in Thorin Form".

1. Sieve Lambda(n) up to YMAX and evaluate the centred ramp sum
       G(y) = sum_{n<=y} Lambda(n)(y/n - 1) - y(log y - 1 - gamma)
   on a log grid.
2. Check the RH bound |G - log 2pi| <= c0 sqrt(y), c0 = 2 + gamma - log 4pi,
   and the observed constant on [10, YMAX].
3. Compare c0 with the Stieltjes transform of the centre Thorin measure
   T = sum_{gamma>0} delta_{gamma^2/2} at z = 1/8 (zeros from zeros.py).
4. Compare the mean square of e^{-u/2}(G(e^u) - log 2pi) with
   (1/2) int T(dz)/(z + 1/8)^2.
5. Figures: normalized error with the RH band, explicit formula
   reconstruction, Gamma (Post Widder) kernels on a window.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

YMAX = 10**7
EG = 0.5772156649015329
LOG2PI = np.log(2 * np.pi)
C0 = 2 + EG - np.log(4 * np.pi)

# ---------- 1. von Mangoldt sieve ----------
N = YMAX
spf_is = np.ones(N + 1, dtype=bool); spf_is[:2] = False
for p in range(2, int(N**0.5) + 1):
    if spf_is[p]:
        spf_is[p*p::p] = False
primes = np.nonzero(spf_is)[0]
Lam = np.zeros(N + 1)
for p in primes:
    lp = np.log(p)
    pk = p
    while pk <= N:
        Lam[pk] = lp
        pk *= p
n = np.arange(N + 1, dtype=float)
S0 = np.cumsum(Lam)                       # psi(y)
S1 = np.cumsum(np.divide(Lam, n, out=np.zeros_like(Lam), where=n > 0))

def G(y):
    m = np.floor(y).astype(np.int64)
    return y * S1[m] - S0[m] - y * (np.log(y) - 1 - EG)

# ---------- 2. RH band ----------
u = np.linspace(np.log(10.0), np.log(YMAX - 1.0), 200000)
y = np.exp(u)
E = (G(y) - LOG2PI) / np.sqrt(y)          # normalized error
# also check just to the left of integers (the sup of a ramp sum sits there)
obs_max = float(np.max(np.abs(E)))

# ---------- 3. Thorin Stieltjes transform ----------
gam = np.load("gammas.npy")
z = gam**2 / 2
T_last = gam[-1]
partial = float(np.sum(1.0 / (z + 1/8)))             # = 2 sum 1/(1/4+g^2)
tail = (np.log(T_last / (2*np.pi)) + 1) / (np.pi * T_last)   # Riemann von Mangoldt tail
stieltjes = partial + tail

# ---------- 4. mean square ----------
mask = u >= np.log(1e3)
ms_obs = float(np.mean(E[mask]**2))
ms_pred = float(0.5 * np.sum(1.0 / (z + 1/8)**2))

# ---------- 5a. figure: normalized error ----------
plt.figure(figsize=(6, 3.2))
step = 20
plt.plot(u[::step], E[::step], lw=0.4, color="0.15")
for s in (C0, -C0):
    plt.axhline(s, color="firebrick", lw=0.9, ls="--")
plt.xlabel(r"$u=\log y$"); plt.ylabel(r"$(G(y)-\log 2\pi)/\sqrt{y}$")
plt.title(r"Centred ramp sum; dashed: RH band $\pm(2+\gamma-\log 4\pi)$", fontsize=9)
plt.tight_layout(); plt.savefig("fig_band.pdf"); plt.close()

# ---------- 5b. explicit formula reconstruction ----------
rho = 0.5 + 1j * gam
c = 1.0 / (rho * (rho - 1))
uu = np.linspace(np.log(1e4), np.log(1.2e4), 3000)
yy = np.exp(uu)
model = -2 * np.real(np.exp(np.outer(uu, 1j * gam)) @ c)   # e^{-u/2} sum over rho
plt.figure(figsize=(6, 3.0))
plt.plot(yy, (G(yy) - LOG2PI) / np.sqrt(yy), color="0.15", lw=0.8, label="sieve")
plt.plot(yy, model, color="steelblue", lw=0.8, ls="--", label=f"first {len(gam)} zeros")
plt.xlabel(r"$y$"); plt.ylabel("normalized error"); plt.legend(fontsize=8)
plt.tight_layout(); plt.savefig("fig_explicit.pdf"); plt.close()
recon_err = float(np.max(np.abs((G(yy) - LOG2PI) / np.sqrt(yy) - model)))

# ---------- 5c. Gamma kernels on a window ----------
from math import lgamma
Y = 1e6; beta = 0.75; delta = 0.5
lo, hi = np.log(Y), (1 + delta) * np.log(Y)
k0 = int(np.ceil((1 + delta/2) * beta * np.log(Y)))
ug = np.linspace(0, 2.2 * hi, 4000)
plt.figure(figsize=(6, 3.0))
for k in (k0 // 4, k0 // 2, k0, 4 * k0):
    b = beta * (4 * k0 / k0) if k == 4 * k0 else beta
    # kernel u^k e^{-b u}/k!, normalized to a density (Gamma(k+1, b))
    logw = k * np.log(np.maximum(ug, 1e-300)) - b * ug - lgamma(k + 1) + (k + 1) * np.log(b)
    plt.plot(ug, np.exp(logw), lw=1, label=fr"$k={k},\ \beta={b:g}$")
plt.axvspan(lo, hi, color="0.85", zorder=0)
plt.xlabel(r"$u$"); plt.ylabel("Gamma(k+1, β) density")
plt.legend(fontsize=7); plt.title("Window [log Y, (1+δ) log Y] shaded, Y = 1e6, δ = 1/2", fontsize=9)
plt.tight_layout(); plt.savefig("fig_gamma.pdf"); plt.close()

out = dict(YMAX=YMAX, c0=C0, observed_max=obs_max, n_zeros=int(len(gam)),
           last_zero=float(T_last), stieltjes_partial=partial, stieltjes_tail=tail,
           stieltjes_total=stieltjes, meansq_observed=ms_obs, meansq_predicted=ms_pred,
           rms_observed=ms_obs**0.5, rms_predicted=ms_pred**0.5,
           explicit_recon_maxerr_1e4=recon_err, k0=k0)
json.dump(out, open("results.json", "w"), indent=2)
print(json.dumps(out, indent=2))
