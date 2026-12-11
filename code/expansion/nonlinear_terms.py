# Nonlinear terms of the averaged counts G_2, G_3.
# H_2(x) = G_2(x) - 2 psi_1(x) + x^2/2,   H_3(x) = G_3(x) - 3 int_0^x G_2 + 3 psi_2(x) - x^3/6,
# the parts of G_k with every factor replaced by dE = dpsi - ds.
# Linear terms: T_2 = psi_1 - x^2/2, T_3 = psi_2 - x^3/6.
import numpy as np
from scipy.signal import fftconvolve
N = 1 << 22
lam = np.zeros(N + 1)
sieve = np.ones(N + 1, bool); sieve[:2] = False
for p in range(2, int(N**0.5) + 1):
    if sieve[p]: sieve[p*p::p] = False
for p in np.nonzero(sieve)[0]:
    q = p
    while q <= N:
        lam[q] = np.log(p); q *= p
lam = lam.astype(np.longdouble)
r2 = fftconvolve(lam.astype(float), lam.astype(float))[:N + 1].astype(np.longdouble)
r3 = fftconvolve(r2.astype(float), lam.astype(float))[:N + 1].astype(np.longdouble)
n = np.arange(N + 1, dtype=np.longdouble)
def c(a): return np.cumsum(a)
psi = c(lam); G2 = c(r2); G3 = c(r3)
# sum_{n<=x} a(n)(x-n) = cumsum of cumsum shifted
def riesz1(a):
    A = c(a); return c(A) - A          # sum_{n<=x} a(n)(x-n) at integer x
def riesz2(a):
    # sum a(n)(x-n)^2/2 = sum_{m<x} R1(m) + R1 average correction: use exact moments
    s0 = c(a); s1 = c(a*n); s2 = c(a*n*n)
    return (n*n*s0 - 2*n*s1 + s2)/2
psi1 = riesz1(lam); psi2 = riesz2(lam); IG2 = riesz1(r2)
H2 = G2 - 2*psi1 + n*n/2
H3 = G3 - 3*IG2 + 3*psi2 - n**3/6
T2 = psi1 - n*n/2; T3 = psi2 - n**3/6
print("x, H2/x, 2T2/x^1.5, H3/x^2, 3T3/x^2.5, share of nonlinear in G3 error")
for x in [10**3, 10**4, 10**5, 10**6, 2*10**6, 4*10**6]:
    print(x, float(H2[x]/x), float(2*T2[x]/x**1.5), float(H3[x]/x**2), float(3*T3[x]/x**2.5))
for lo, hi in [(10**3, 10**4), (10**4, 10**5), (10**5, 10**6), (10**6, 4*10**6)]:
    s = slice(lo, hi)
    print(lo, hi, "max|H2|/x %.3f  mean H2/x %.3f  max|H3|/x^2 %.4f  mean H3/x^2 %.4f  max|3H2-term|/x^2 %.4f" % (
        float(np.max(np.abs(H2[s])/n[s])), float(np.mean(H2[s]/n[s])),
        float(np.max(np.abs(H3[s])/n[s]**2)), float(np.mean(H3[s]/n[s]**2)),
        float(np.max(np.abs(3*riesz1(np.diff(H2, prepend=0))[s])/n[s]**2))))
