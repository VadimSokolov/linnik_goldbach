"""Second order term of the averaged Goldbach count.

G(x)   = sum_{n<=x} psi_2(n)                    (endpoint counted fully)
G0(x)  = G(x) - psi_2(x)/2                      (half weight at the endpoint, as in explicit formulas)
J(x)   = G(x) - x^2/2 + 2 sum_rho x^{rho+1}/(rho(rho+1)) + 2 x log 2 pi        (Proposition decomp)
J0(x)  = J(x) - psi_2(x)/2
ZZ(x)  = sum_{rho,rho'} Gamma(rho)Gamma(rho')/Gamma(rho+rho'+1) x^{rho+rho'}  (zero zero term)
Run: python3 second_order.py
"""
import os, numpy as np
from scipy.special import loggamma
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(HERE, "second_order_results.txt"), "w")
def say(*a):
    s = " ".join(str(v) for v in a); print(s); out.write(s + "\n"); out.flush()

XMAX = 50_000_000
s = np.ones(XMAX + 1, bool); s[:2] = False
for p in range(2, int(XMAX ** .5) + 1):
    if s[p]: s[p * p::p] = False
P = np.nonzero(s)[0]; Lam = np.zeros(XMAX + 1); Lam[P] = np.log(P)
for p in P[P <= int(XMAX ** .5)]:
    q = p * p
    while q <= XMAX: Lam[q] = np.log(p); q *= p
psi = np.cumsum(Lam)
gam = np.load(os.path.join(HERE, "gammas.npy"))
NZ = len(gam)
rho = 0.5 + 1j * gam
c1 = 1 / (rho * (rho + 1))

# grid: consecutive pairs (x, x+1) at log spaced points so both parities are sampled
base = np.unique(np.round(np.exp(np.linspace(np.log(1e5), np.log(XMAX - 2), 900))).astype(np.int64))
xs = np.sort(np.concatenate([base, base + 1]))
G = np.array([np.dot(Lam[1:x + 1], psi[x - 1::-1][:x]) for x in xs])
P2 = np.array([np.dot(Lam[1:x], Lam[x - 1:0:-1]) for x in xs])     # psi_2(x)
xf = xs.astype(float)
H = np.array([-4 * np.real(np.sum(np.exp(1j * gam * np.log(x)) * c1)) for x in xf]) * xf ** 1.5
J = G - xf ** 2 / 2 - H + 2 * xf * np.log(2 * np.pi)
J0 = J - P2 / 2
ev = xs % 2 == 0
say("zeros used: %d" % NZ)
say("J/x:   mean %.4f sd %.4f | even x mean %.4f | odd x mean %.4f" % ((J / xf).mean(), (J / xf).std(), (J / xf)[ev].mean(), (J / xf)[~ev].mean()))
say("J0/x:  mean %.4f sd %.4f | even x mean %.4f | odd x mean %.4f" % ((J0 / xf).mean(), (J0 / xf).std(), (J0 / xf)[ev].mean(), (J0 / xf)[~ev].mean()))
say("psi2(x)/(2x): mean over all x %.4f" % (P2 / (2 * xf)).mean())

# zero zero term, both signs of ordinates
r = np.concatenate([rho, np.conj(rho)])
lg = loggamma(r)
LG = lg[:, None] + lg[None, :] - loggamma(r[:, None] + r[None, :] + 1)
C = np.exp(LG)
def ZZ(x):
    a = np.exp(1j * np.imag(r) * np.log(x))
    return float(np.real(a @ C @ a)) * x
Z = np.array([ZZ(x) for x in xf])
say("ZZ/x: mean %.4f sd %.4f" % ((Z / xf).mean(), (Z / xf).std()))
res = J0 - Z
say("corr(J0, ZZ) = %.4f" % np.corrcoef(J0 / xf, Z / xf)[0, 1])
say("residual (J0 - ZZ)/x: mean %.4f sd %.4f max %.4f" % ((res / xf).mean(), (res / xf).std(), abs(res / xf).max()))
say("residual / sqrt(x) log^2 x: max %.4f" % abs(res / (np.sqrt(xf) * np.log(xf) ** 2)).max())
say("J0 / sqrt(x) log^2 x: max %.4f ; J0/x max %.4f" % (abs(J0 / (np.sqrt(xf) * np.log(xf) ** 2)).max(), abs(J0 / xf).max()))
# least squares fit of the size of J0 and of residual
for name, y in (("J0", J0), ("J0-ZZ", res)):
    big = abs(y) > 0
    cf = np.polyfit(np.log(xf), np.log(abs(y) + 1e-9), 1)
    say("  log|%s| ~ %.3f log x + %.3f  (envelope fit over log x)" % (name, cf[0], cf[1]))
    # envelope: max over blocks
    edges = np.linspace(np.log(1e5), np.log(XMAX), 9)
    for a, b in zip(edges[:-1], edges[1:]):
        m = (np.log(xf) >= a) & (np.log(xf) < b)
        say("    block x in [%.1e,%.1e): max |%s|/x = %.4f, max |%s|/sqrt(x) = %.2f" % (np.exp(a), np.exp(b), name, np.max(abs(y[m]) / xf[m]), name, np.max(abs(y[m]) / np.sqrt(xf[m]))))
np.savez(os.path.join(HERE, "second_order_data.npz"), xs=xs, G=G, P2=P2, H=H, J=J, J0=J0, Z=Z)

fig, ax = plt.subplots(2, 1, figsize=(4.6, 4.2), sharex=True)
ax[0].semilogx(xf, J / xf, ",", alpha=.6, label=r"$J(x)/x$")
ax[0].semilogx(xf, J0 / xf, ",", alpha=.6, label=r"$J_0(x)/x$")
ax[0].legend(fontsize=7, markerscale=20); ax[0].axhline(0, color="k", lw=.4)
ax[1].semilogx(xf, J0 / np.sqrt(xf), lw=.5, label=r"$J_0(x)/\sqrt{x}$")
ax[1].semilogx(xf, Z / np.sqrt(xf), lw=.5, ls="--", label=r"zero zero term$/\sqrt{x}$")
ax[1].legend(fontsize=7); ax[1].set_xlabel(r"$x$")
plt.tight_layout(); plt.savefig(os.path.join(HERE, "figures", "second_order_J0.pdf")); plt.close()
out.close()
