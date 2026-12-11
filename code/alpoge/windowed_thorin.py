"""Windowed (Gamma localized) 2 sin^2 Thorin densities for the ramp sum.

For beta > 1 the Gamma weighted transform is absolutely convergent and
    A_k(s) = log(2 pi) s^{-(k+1)} + sum_rho R_rho (s - rho)^{-(k+1)} + O((beta+2)^{-(k+1)}),
    R_rho = 1/(rho(1 - rho)).
The windowed Thorin density is
    pi * xi * U_{k,beta}(xi^2/2) = A_k(beta) - Re A_k(beta + i xi).

Outputs
  fig_recovery.pdf  renormalized densities d^{k+1} pi xi U for several k (d = beta - 1/2),
                    converging to -1/(1/4 + gamma^2) at the ordinates
  fig_growth.pdf    (sup_xi |Re A_k(beta + i xi)|)^{1/(k+1)} against k, true zeros and
                    with a hypothetical zero pair off the line
  windowed_results.json
"""
import json
import numpy as np
if not hasattr(np, 'trapezoid'):  # numpy < 2.0
    np.trapezoid = np.trapz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LOG2PI = np.log(2 * np.pi)
EG = 0.5772156649015329
gam_all = np.load("gammas.npy")
beta = 1.1
d = beta - 0.5


def zero_set(gmax, extra=None):
    g = gam_all[gam_all < gmax]
    rho = np.concatenate([0.5 + 1j * g, 0.5 - 1j * g])
    if extra is not None:
        rho = np.concatenate([rho, extra])
    R = 1.0 / (rho * (1 - rho))
    return rho, R


def A_k_scaled(k, s, rho, R, scale):
    """scale^{k+1} A_k(s) for an array s, computed stably."""
    s = np.asarray(s, dtype=complex)
    out = R[None, :] * (scale / (s[:, None] - rho[None, :])) ** (k + 1)
    tot = out.sum(axis=1) + LOG2PI * (scale / s) ** (k + 1)
    nn = np.arange(1, 60)
    triv = -(1.0 / (2 * nn * (2 * nn + 1)))[None, :] * (scale / (s[:, None] + 2 * nn[None, :])) ** (k + 1)
    return tot + triv.sum(axis=1)


def U_scaled(k, xi, rho, R, scale):
    """scale^{k+1} * pi * xi * U_{k,beta}(xi^2/2)."""
    a0 = A_k_scaled(k, np.array([beta + 0j]), rho, R, scale)[0].real
    a = A_k_scaled(k, beta + 1j * xi, rho, R, scale)
    return a0 - a.real


res = {}

# ---------- recovery of the centre Thorin atoms ----------
rho, R = zero_set(300.0)
xi = np.linspace(8, 45, 120001)
plt.figure(figsize=(6, 3.4))
for k, col in ((5, "0.6"), (40, "steelblue"), (400, "0.1")):
    y = np.concatenate([U_scaled(k, xi[i:i+20000], rho, R, d) for i in range(0, len(xi), 20000)])
    plt.plot(xi, y, lw=0.6, color=col, label=f"k = {k}")
g5 = gam_all[(gam_all > 8) & (gam_all < 45)]
plt.plot(g5, -1 / (0.25 + g5**2), "o", ms=3.5, mfc="none", color="firebrick",
         label=r"$-1/(1/4+\gamma^2)$")
plt.ylim(-0.006, 0.006)
plt.xlabel(r"$\xi$"); plt.ylabel(r"$d^{k+1}\,\pi\xi\,U_{k,\beta}(\xi^2/2)$")
plt.title(r"Windowed Thorin densities, $\beta=1.1$, $d=\beta-1/2$", fontsize=9)
plt.legend(fontsize=7, loc="upper right")
plt.tight_layout(); plt.savefig("fig_recovery.pdf"); plt.close()

atoms = []
for k in (40, 400, 4000):
    vals = U_scaled(k, gam_all[:5], rho, R, d)
    atoms.append([float(v) for v in vals])
res["atoms_first5"] = {"k40": atoms[0], "k400": atoms[1], "k4000": atoms[2],
                       "target": [float(-1 / (0.25 + g**2)) for g in gam_all[:5]]}
# off ordinate: midpoint of first two zeros
mid = 0.5 * (gam_all[0] + gam_all[1])
res["off_ordinate_k400"] = float(U_scaled(400, np.array([mid]), rho, R, d)[0])

# ---------- growth rate: true zeros versus a hypothetical off line pair ----------
b0, g0 = 0.75, 20.0
fake = np.array([b0 + 1j * g0, b0 - 1j * g0, 1 - b0 + 1j * g0, 1 - b0 - 1j * g0])
rho_f, R_f = zero_set(300.0, extra=fake)
ks = np.arange(2, 161, 2)
rate_true, rate_fake = [], []
centres = list(gam_all[:5]) + [g0]
for k in ks:
    h = d / (8.0 * (k + 1))
    xg = np.concatenate([np.arange(c - 0.7, c + 0.7, h) for c in centres] + [np.linspace(0, 120, 4000)])
    sup_t = np.max(np.abs(A_k_scaled(k, beta + 1j * xg, rho, R, d).real))
    sup_f = np.max(np.abs(A_k_scaled(k, beta + 1j * xg, rho_f, R_f, d).real))
    rate_true.append(float(sup_t ** (1 / (k + 1)) / d))
    rate_fake.append(float(sup_f ** (1 / (k + 1)) / d))
plt.figure(figsize=(6, 3.2))
plt.plot(ks, rate_true, color="0.1", lw=1, label="zeros below height 300 (on the line)")
plt.plot(ks, rate_fake, color="firebrick", lw=1, label=r"with a quadruple $0.75\pm 20i$, $0.25\pm 20i$")
plt.axhline(1 / (beta - 0.5), color="0.1", ls=":", lw=0.8)
plt.axhline(1 / (beta - b0), color="firebrick", ls=":", lw=0.8)
plt.xlabel(r"$k$"); plt.ylabel("envelope growth rate")
plt.title(r"Growth rate of the windowed Thorin envelope, $\beta=1.1$; dotted: $1/(\beta-\Theta)$", fontsize=8.5)
plt.legend(fontsize=7)
plt.tight_layout(); plt.savefig("fig_growth.pdf"); plt.close()
res["growth"] = {"k": ks.tolist(), "true": rate_true, "fake": rate_fake,
                 "limit_true": 1 / (beta - 0.5), "limit_fake": 1 / (beta - b0)}

# ---------- sieve check of the representation at small k ----------
YMAX = 10**7
N = YMAX
isp = np.ones(N + 1, dtype=bool); isp[:2] = False
for p in range(2, int(N**0.5) + 1):
    if isp[p]:
        isp[p*p::p] = False
Lam = np.zeros(N + 1)
for p in np.nonzero(isp)[0]:
    pk = p
    while pk <= N:
        Lam[pk] = np.log(p); pk *= p
n = np.arange(N + 1, dtype=float)
S0 = np.cumsum(Lam)
S1 = np.cumsum(np.divide(Lam, n, out=np.zeros_like(Lam), where=n > 0))
U_MAX = np.log(YMAX - 1.0)
uu = np.linspace(0.0, U_MAX, 400001)
yy = np.exp(uu); m = np.floor(yy).astype(np.int64)
gu = yy * S1[m] - S0[m] - yy * (np.log(yy) - 1 - EG)
rho_all = np.concatenate([0.5 + 1j * gam_all, 0.5 - 1j * gam_all])
c_all = -1.0 / (rho_all * (rho_all - 1))      # g(u) = log 2pi + sum c e^{rho u} + small


def tail_model(k, s):
    # int_{U_MAX}^inf u^k/k! e^{-su} [log2pi + sum c e^{rho u}] du via upper incomplete gamma
    import mpmath as mp
    def up(a):
        return complex(mp.gammainc(k + 1, U_MAX * a) / a ** (k + 1) / mp.factorial(k))
    tot = LOG2PI * up(complex(s))
    for c, r in zip(c_all, rho_all):
        tot += c * up(complex(s - r))
    for nn in range(1, 30):
        tot += -up(complex(s + 2 * nn)) / (2 * nn * (2 * nn + 1))
    return tot


check = []
from math import lgamma
for k in (0, 1, 2, 3):
    for s in (beta + 0j, beta + 14.134725j):
        w = np.exp(k * np.log(np.maximum(uu, 1e-300)) - lgamma(k + 1)) * np.exp(-s * uu)
        if k == 0:
            w = np.exp(-s * uu)
        direct = np.trapezoid(gu * w, uu) + tail_model(k, s)
        model = A_k_scaled(k, np.array([s]), rho_all, c_all, 1.0)[0]
        check.append(dict(k=k, s=str(s), direct=[direct.real, direct.imag],
                          model=[model.real, model.imag], absdiff=float(abs(direct - model))))
res["sieve_check"] = check
json.dump(res, open("windowed_results.json", "w"), indent=2)
print(json.dumps({k: v for k, v in res.items() if k != "growth"}, indent=1))
print("growth last:", rate_true[-1], rate_fake[-1], "limits", 1/(beta-0.5), 1/(beta-b0))
