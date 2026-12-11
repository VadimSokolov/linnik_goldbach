"""Thorin positivity for real Dirichlet characters: D(t) = Re Lam'/Lam(alpha+it) - Lam'/Lam(alpha),
Lam(s,chi) = (q/pi)^(s/2) Gamma((s+a)/2) L(s,chi).  D''(0) = -(1/8) psi''((alpha+a)/2) - (L'/L)''(alpha).
Positivity at level alpha requires D(t) >= 0 for all t; D(0) = D'(0) = 0, so D''(0) >= 0 is necessary."""
import mpmath as mp, sys
mp.mp.dps = 25
def jacobi_kronecker(D, n):
    # Kronecker symbol (D/n) for fundamental discriminant D, n >= 1
    from sympy.functions.combinatorial.numbers import jacobi_symbol
    if n == 0: return 0
    r = 1; m = n
    e = 0
    while m % 2 == 0: m //= 2; e += 1
    if e:
        if D % 2 == 0: return 0
        k2 = 1 if D % 8 in (1, 7) else -1
        r *= k2 ** e
    return int(r * jacobi_symbol(D % m, m)) if m > 1 else int(r)
def chi_table(D):
    q = abs(D); return [jacobi_kronecker(D, n) if n > 0 else 0 for n in range(q + 1)]
def logderiv_L(s, D, tab):
    q = abs(D)
    # L(s,chi) = q^-s sum_a chi(a) zeta(s, a/q)
    L  = mp.fsum(tab[a] * mp.zeta(s, mp.mpf(a) / q) for a in range(1, q) if tab[a]) 
    L1 = mp.fsum(tab[a] * mp.zeta(s, mp.mpf(a) / q, 1) for a in range(1, q) if tab[a])
    return L1 / L - mp.log(q)
def lam_logderiv(s, D, tab):
    q = abs(D); a = 1 if D < 0 else 0
    return mp.mpf(1)/2 * mp.log(mp.mpf(q) / mp.pi) + mp.digamma((s + a) / 2) / 2 + logderiv_L(s, D, tab)
def Dfun(alpha, t, D, tab):
    return mp.re(lam_logderiv(mp.mpc(alpha, t), D, tab)) - mp.re(lam_logderiv(mp.mpf(alpha), D, tab))
if __name__ == "__main__":
    mp.mp.dps = 15
    discs = [-3, -4, -7, -8, -11, -19, -23, -43, -67, -163]
    alphas = [0.75, 1.5, 2.0]
    print("minimum of D on the grid t = 0.25, 0.5, ..., 10 and the t where it occurs", flush=True)
    for D in discs:
        tab = chi_table(D); row = []
        for al in alphas:
            vals = [(float(Dfun(al, mp.mpf(k) / 4, D, tab)), k / 4) for k in range(1, 41)]
            row.append(min(vals))
        print(D, " ".join("alpha=%.2f: %+.5f at t=%.2f |" % (al, r[0], r[1]) for al, r in zip(alphas, row)), flush=True)
