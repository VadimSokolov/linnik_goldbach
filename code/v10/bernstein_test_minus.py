"""Downward side: psi(s) = s - P(-s), exponent of sum of (1 + cos).  Same forward difference test."""
import mpmath as mp, sys
mp.mp.dps=40
def pressure_mp_signed(r,sign,N=36):
    if r==0: return mp.mpf(0)
    idx=range(-N,N+1); M=mp.matrix(2*N+1,2*N+1)
    bes={k:mp.besseli(k,r)*mp.e**(-r)*(sign**k) for k in range(0,3*N+1)}
    for a,n in enumerate(idx):
        for b,m in enumerate(idx): M[a,b]=bes[abs(2*n-m)]
    E=mp.eig(M,left=False,right=False)
    lam=max(abs(x) for x in E)
    return mp.log(lam)+r
if __name__=="__main__":
    h=mp.mpf(sys.argv[1]); n_pts=int(sys.argv[2]); sign=int(sys.argv[3])
    f=[i*h-pressure_mp_signed(i*h,sign) for i in range(n_pts)]
    print("values:",[mp.nstr(x,10) for x in f[:6]],"last",mp.nstr(f[-1],15),"last minus s/2",mp.nstr(f[-1]-(n_pts-1)*h/2,15))
    d=f[:]
    for n in range(1,min(n_pts,15)):
        d=[d[i+1]-d[i] for i in range(len(d)-1)]
        sg=[(-1)**(n-1)*x for x in d]
        print("order",n,"min signed",mp.nstr(min(sg),6),"at",sg.index(min(sg)),"max",mp.nstr(max(sg),6))
