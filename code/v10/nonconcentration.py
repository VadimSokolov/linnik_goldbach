"""Does the prime exponential sum concentrate where the dyadic sum is large?
N = 2^n.  S(alpha) = sum_{p<=N} log p e(p alpha),  G(alpha) = sum_{1<=nu<=L} e(2^nu alpha), L = n,
on the grid alpha = j/M, M = 4N.  Major arcs: |alpha - a/q| <= 1/(qQ), q <= P, Q = N/P.
For each level c: F_c = {|G| >= cL} minus major arcs;  report |F_c|, the mass int_{F_c} |S|^2,
and rho(c) = (mass/|F_c|) / (mean of |S|^2 over the minor arcs).  Independence predicts rho = 1."""
import numpy as np, sys
from math import gcd
n=int(sys.argv[1]) if len(sys.argv)>1 else 22
N=2**n; L=n; M=4*N
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
a=np.zeros(M); p=np.nonzero(s)[0]; a[p]=np.log(p)
S2=np.abs(np.fft.fft(a))**2; del a          # |S(-j/M)|^2 = |S(j/M)|^2
j=np.arange(M,dtype=np.int64)
G=np.zeros(M,dtype=complex)
for nu in range(1,L+1):
    G+=np.exp(2j*np.pi*((j*(2**nu))%M)/M)
g=np.abs(G)/L; del G
for Pexp in (0.25,0.4):
    P=int(N**Pexp); Q=N/P
    major=np.zeros(M,bool)
    for q in range(1,P+1):
        w=int(np.ceil(M/(q*Q)))
        for b in range(0,q+1):
            if gcd(b,q)!=1 and not (b==0 and q==1): continue
            c0=int(round(b*M/q)); lo=max(0,c0-w); hi=min(M,c0+w+1)
            major[lo:hi]=True
    minor=~major
    mean_minor=S2[minor].mean(); tot=S2.sum()
    print("N=2^%d  P=N^%.2f=%d  minor arcs: measure %.3f, share of int|S|^2 %.3f, mean |S|^2/(N log N) = %.3f, sup|S| on minor = N^%.3f"%(n,Pexp,P,minor.mean(),S2[minor].sum()/tot,mean_minor/(N*np.log(N)),np.log(np.sqrt(S2[minor].max()))/np.log(N)))
    print("   c    |F_c| as power of N   rho(c)   sup|S| on F_c as power of N   points")
    for c in (0.2,0.3,0.4,0.5,0.55,0.6,0.65,0.7,0.75,0.8):
        F=minor&(g>=c); k=int(F.sum())
        if k<20: print("  %.2f   too few points (%d)"%(c,k)); continue
        rho=S2[F].mean()/mean_minor
        print("  %.2f   %+.3f              %.3f     %.3f                       %d"%(c,np.log(k/M)/np.log(N),rho,np.log(np.sqrt(S2[F].max()))/np.log(N),k))
    # weighted version: the quantity in the second moment, int_minor |S|^2 |G|^(2k) against independence
    for k in (1,2,3):
        num=(S2[minor]*g[minor]**(2*k)).mean(); den=mean_minor*(g[minor]**(2*k)).mean()
        print("   int_minor |S|^2|G|^%d / (mean|S|^2 * mean|G|^%d) = %.3f ;  mean (|G|/L)^%d on minor = %.4f, (c1)^%d = %.4f"%(2*k,2*k,num/den,2*k,(g[minor]**(2*k)).mean(),2*k,0.7163436**(2*k)))
