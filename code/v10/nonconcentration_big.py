"""Larger N, half circle, chunked.  alpha = j/M, 0 <= j <= M/2, M = 2N.
Reports: rho(c), sup exponents, weighted ratios, and the fourth moment of S on the minor arcs,
int_m |S|^4 as a power of N.  Optional base b for the lacunary sum G_b = sum_{1<=nu<=L_b} e(b^nu alpha)."""
import numpy as np, sys
n=int(sys.argv[1]); base=int(sys.argv[2]) if len(sys.argv)>2 else 2; Pexp=float(sys.argv[3]) if len(sys.argv)>3 else 0.4
N=2**n; M=2*N; H=M//2+1
s=np.ones(N+1,bool); s[:2]=False
for i in range(2,int(N**.5)+1):
    if s[i]: s[i*i::i]=False
a=np.zeros(M,dtype=np.float64); p=np.nonzero(s)[0]; a[p]=np.log(p); del s,p
S2=(np.abs(np.fft.rfft(a))**2).astype(np.float64); del a
L=int(np.floor(np.log(N)/np.log(base)))
g=np.empty(H,dtype=np.float32); CH=1<<21
pw=[pow(base,nu,M) for nu in range(1,L+1)]
for st in range(0,H,CH):
    j=np.arange(st,min(H,st+CH),dtype=np.int64); G=np.zeros(len(j),dtype=np.complex128)
    for b in pw: G+=np.exp((2j*np.pi/M)*((j*b)%M))
    g[st:st+len(j)]=np.abs(G)/L
P=int(N**Pexp); Q=N/P
major=np.zeros(H,bool)
for q in range(1,P+1):
    w=int(np.ceil(M/(q*Q)))
    bs=np.arange(0,q//2+2)
    bs=bs[np.gcd(bs,q)==1] if q>1 else np.array([0,1])
    c0=np.rint(bs*(M/q)).astype(np.int64)
    for c in c0:
        lo=max(0,c-w); hi=min(H,c+w+1)
        if lo<hi: major[lo:hi]=True
minor=~major; Sm=S2[minor]; gm=g[minor].astype(np.float64); del major
mean_minor=Sm.mean(); meas=minor.mean()
I4=2*(Sm**2).sum()/M        # integral over the minor arcs of |S|^4 (both halves)
I2=2*Sm.sum()/M
print("N=2^%d base %d L=%d P=N^%.2f=%d: minor measure %.3f, int_m|S|^2/(N log N)=%.3f, int_m|S|^4 = N^%.4f, sup_m|S| = N^%.3f"%(n,base,L,Pexp,P,meas,I2/(N*np.log(N)),np.log(I4)/np.log(N),0.5*np.log(Sm.max())/np.log(N)))
for c in (0.3,0.4,0.5,0.55,0.6,0.65,0.7,0.75,0.8):
    F=gm>=c; k=int(F.sum())
    if k<20: print("  c=%.2f too few points (%d)"%(c,k)); continue
    print("  c=%.2f |F_c|=N^%+.3f rho=%.3f sup=N^%.3f points=%d"%(c,np.log(k*meas/len(gm))/np.log(N),Sm[F].mean()/mean_minor,0.5*np.log(Sm[F].max())/np.log(N),k))
print("  weighted ratios k=1,2,3:"," ".join("%.4f"%((Sm*gm**(2*k)).mean()/(mean_minor*(gm**(2*k)).mean())) for k in (1,2,3)),
      " mean g^2,g^4,g^6: %.4f %.5f %.6f"%tuple((gm**(2*k)).mean() for k in (1,2,3)))
