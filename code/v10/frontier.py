"""c1 as a function of sigma, and the (sigma, C1) frontier for each K."""
import numpy as np, csv
from math import sqrt, log
from scipy.optimize import brentq
from pressure import c1_of_sigma, rate_dir, LOG2
C0=0.6601618158; R0=1.93656
A={1:0.27926,2:0.05549,3:0.013598,4:0.003992}
def C2(C1,pf): return 0.5*(C1-2)*R0*C0+pf*LOG2/2
def crit(K,C1,c1,pf):
    i=(K+1)//2; j=K//2; c=C2(C1,pf)
    return sqrt(A[i]+c*c1**(2*i-2))*sqrt(A[j]+c*c1**(2*j-2))
rows=[]
for s in np.round(np.arange(0.70,0.8001,0.005),4):
    c1=c1_of_sigma(s)
    row=[s,(2*s-1),c1]
    for K in (5,6,7,8):
        row.append(brentq(lambda C: crit(K,C,c1,5/9)-1,2,60))
    rows.append(row)
with open('../data/c1_sigma_frontier.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['sigma','rate_over_log2','c1','C1max_K5','C1max_K6','C1max_K7','C1max_K8'])
    for r in rows: w.writerow([f"{x:.6f}" for x in r])
for r in rows: print(" ".join(f"{x:.5f}" for x in r))
# largest sigma for K=7 with C1=6.7814, two conventions for log P/log N
for pf,name in ((5/9,'P=N^(4/9)'),(0.6,'P=N^(2/5)')):
    cstar=brentq(lambda c: crit(7,6.7814,c,pf)-1,0.5,0.95)
    sig=(rate_dir(cstar)/LOG2+1)/2
    print(name,'c1*',cstar,'sigma*',sig)
    for K in (6,):
        cs=brentq(lambda c: crit(K,6.7814,c,pf)-1,0.3,0.95); print('  K=6 c1*',cs,'sigma*',(rate_dir(cs)/LOG2+1)/2)
