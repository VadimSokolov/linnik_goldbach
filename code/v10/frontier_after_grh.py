"""After the Dirichlet GRH: the criterion with GRH major arcs (log P/log N = 1/2),
thresholds for K = 4..7, the sigma needed for K = 5 at Lichtman's C1,
the effect of the extrapolated A(k), and the heuristic level of distribution C1 = 4/theta."""
import numpy as np
from math import sqrt
from scipy.optimize import brentq
from pressure import c1_of_sigma, LOG2
C0=0.6601618158; R0=1.93656
A_pub={1:0.27926,2:0.05549,3:0.013598,4:0.003992}
A_ext={1:0.27848,2:0.05459,3:0.012698,4:0.003092}
def C2(C1,pf,R0=R0): return 0.5*(C1-2)*R0*C0+pf*LOG2/2
def crit(K,C1,c1,pf,A=A_pub):
    i=(K+1)//2; j=K//2; c=C2(C1,pf)
    return sqrt(A[i]+c*c1**(2*i-2))*sqrt(A[j]+c*c1**(2*j-2))
c1G=0.7163436
print("Criterion now unconditional (sigma=3/4, P=sqrt N), C1=6.7814:")
for K in (4,5,6,7,8): print("  K",K,round(crit(K,6.7814,c1G,0.5),4))
print("Thresholds on C1 (published A / extrapolated A), and heuristic theta = 4/C1:")
for K in (3,4,5,6,7):
    t1=brentq(lambda C: crit(K,C,c1G,0.5)-1,2.01,40)
    t2=brentq(lambda C: crit(K,C,c1G,0.5,A_ext)-1,2.01,40)
    print("  K",K,round(t1,3),round(t2,3),"theta >=",round(4/t1,3))
print("sigma needed for K=5 at C1=6.7814, P from the same sigma (pf = 1/2 and 4/9):")
for pf in (0.5,4/9):
    cs=brentq(lambda c: crit(5,6.7814,c,pf)-1,0.3,0.9)
    from pressure import rate_dir
    print("  pf",round(pf,3),"c1*",round(cs,5),"sigma*",round((rate_dir(cs)/LOG2+1)/2,4))
print("c1 for sigma below 3/4:")
for s in (0.70,0.72,0.74,0.75): print("  ",s,round(c1_of_sigma(s),5))
print("K=4 with C1 and sigma=3/4: threshold",round(brentq(lambda C: crit(4,C,c1G,0.5)-1,2.01,40),3))
