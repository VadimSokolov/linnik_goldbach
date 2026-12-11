"""Chapter 4: how much depth does Linnik's problem need?
Zero free half plane Re s > theta = 1 - eta for the Dirichlet L functions.
Minor arcs from the explicit formula: S(alpha) << N/P + N^theta (sqrt(N/P) + sqrt(P)), so with P = N^a
sigma = max(1 - a, theta + (1 - a)/2).  Two dissections: a = 4/9 (major arcs available without hypothesis)
and a = 1/2 (major arcs as under GRH; an assumption for theta > 1/2)."""
import numpy as np
from math import sqrt
from scipy.optimize import brentq
from pressure import c1_of_sigma, rate_dir, LOG2
C0=0.6601618158; R0=1.93656
A={1:0.27926,2:0.05549,3:0.013598,4:0.003992}
def crit(K,C1,c1,pf):
    i=(K+1)//2; j=K//2; c=0.5*(C1-2)*R0*C0+pf*LOG2/2
    return sqrt(A[i]+c*c1**(2*i-2))*sqrt(A[j]+c*c1**(2*j-2))
def sigma_star(K,pf,C1=6.7814):
    cs=brentq(lambda c: crit(K,C1,c,pf)-1,0.3,0.95)
    return cs,(rate_dir(cs)/LOG2+1)/2
for a,name in ((4/9,'P = N^(4/9)'),(0.5,'P = N^(1/2)')):
    pf=1-a
    print(name)
    for K in (5,6,7,8):
        cs,sg=sigma_star(K,pf)
        th=sg-(1-a)/2
        print("  K=%d  c1*=%.5f  sigma*=%.4f  theta*=%.4f  eta*=%.4f  (needs sigma* >= %.4f for the N/P term)"%(K,cs,sg,th,1-th,1-a))
print("K as a function of eta (a = 1/2):")
for eta in (0.40,0.42,0.44,0.45,0.46,0.47,0.48,0.49,0.50):
    th=1-eta; sg=th+0.25; c1=c1_of_sigma(sg)
    Ks=[K for K in (5,6,7,8) if crit(K,6.7814,c1,0.5)<1]
    print("  eta=%.2f theta=%.2f sigma=%.2f c1=%.5f least K=%s  Linnik exponent 1/eta=%.3f"%(eta,th,sg,c1,min(Ks) if Ks else '>8',1/eta))
