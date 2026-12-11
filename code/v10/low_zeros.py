"""Low zeros of L(s, chi_D) on the critical line, 0 < t <= TMAX, from sign changes of the real function
Lambda(1/2 + it, chi) = (q/pi)^((s+a)/2) Gamma((s+a)/2) L(s, chi), and the zero sum form of D(t)."""
import mpmath as mp, sys
from dirichlet_thorin_check import chi_table
mp.mp.dps = 15
def Lam(t, D, tab):
    q = abs(D); a = 1 if D < 0 else 0; s = mp.mpc(0.5, t)
    L = mp.fsum(tab[n] * mp.zeta(s, mp.mpf(n) / q) for n in range(1, q) if tab[n]) * mp.power(q, -s)
    v = mp.power(mp.mpf(q) / mp.pi, (s + a) / 2) * mp.gamma((s + a) / 2) * L
    return mp.re(v) * mp.exp(mp.pi * t / 4)      # real up to rounding; rescaled against the decay of Gamma
TMAX = 12.0; H = 0.05
for D in [int(x) for x in sys.argv[1:]]:
    tab = chi_table(D); zs = []
    prev_t = mp.mpf('0.001'); prev = Lam(prev_t, D, tab)
    t = prev_t
    while t < TMAX:
        t2 = t + H; v = Lam(t2, D, tab)
        if prev * v < 0:
            zs.append(float(mp.findroot(lambda u: Lam(u, D, tab), (t, t2), solver='anderson', tol=1e-10)))
        prev = v; t = t2
    print(D, len(zs), " ".join("%.4f" % z for z in zs), flush=True)
