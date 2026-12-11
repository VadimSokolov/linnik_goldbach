"""Sup over sigma of the best q-aspect zero-density exponent A(sigma), T = q^{o(1)}.

Sum_{chi mod q} N(sigma,T,chi) <= q^{A(sigma)(1-sigma)+o(1)}.  Under a zero-free
half-plane Re s > theta (theta < 1) for all L(s,chi), the smoothed explicit formula
gives p(q,a) << q^{ell+eps} with ell = max(2, sup_{1/2<=sigma<=theta} A(sigma)).
Inputs: Ingham/Montgomery 3/(2-s), Huxley 3/(3s-1) (q-aspect, Chen-Gupta-Li (1.4),(1.5)),
trivial 1/(1-s), and Chen-Gupta-Li arXiv:2507.08296 Theorem 1.2 with q1 = 1 or q1 = q
(the only divisors available for prime q, the worst case).
"""
import numpy as np

def cgl_first(s, u):   # q1 = q^u, T = q^o(1); exponent of q divided by (1-s)
    t1 = (1 + u/3) * 3*(1-s)/(1+s)
    t2 = (1 - u/2) * 3*(1-s)/s
    t3 = -u/2 + (21 - 20*s)/6
    t4 = 15*(1-s)/(3+5*s)
    return max(t1, t2, t3, t4) / (1-s)

def cgl_second(s, u):  # valid for q1 >= sqrt(q), i.e. u >= 1/2
    B = (37 + 3*u - np.sqrt(9*u*u + 222*u - 71)) / 12
    return max(2 + u/3, 3 - 3*u/4, B, 30/13)

def A(s, us=(0.0, 1.0)):
    c = [1/(1-s), 3/(2-s), 3/(3*s-1)]
    for u in us:
        c.append(cgl_first(s, u))
        if u >= 0.5:
            c.append(cgl_second(s, u))
    return min(c)

for theta in (7/8, 0.99, 0.999):
    S = np.linspace(0.5 + 1e-9, theta, 200001)
    vals = np.array([A(s) for s in S])
    i = vals.argmax()
    print(f"theta={theta:.3f}  sup A = {vals[i]:.6f} at sigma = {S[i]:.6f}   (7/3 = {7/3:.6f}, 12/5 = 2.4)")
# Huxley-only baseline (what gives 2.4)
S = np.linspace(0.5 + 1e-9, 7/8, 200001)
print("baseline Ingham+Huxley sup:", max(min(1/(1-s), 3/(2-s), 3/(3*s-1)) for s in S))
