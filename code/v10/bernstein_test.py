"""Is phi(s) = s - P(s) a Bernstein function?  Necessary: (-1)^(n-1) Delta_h^n phi >= 0 for all n,h."""
import mpmath as mp, sys
mp.mp.dps=40
def pressure_mp(r,N=36):
    if r==0: return mp.mpf(0)
    idx=range(-N,N+1)
    M=mp.matrix(2*N+1,2*N+1)
    bes={k:mp.besseli(k,r)*mp.e**(-r) for k in range(0,3*N+1)}
    for a,n in enumerate(idx):
        for b,m in enumerate(idx):
            M[a,b]=bes[abs(2*n-m)]
    # power iteration (real positive leading eigenvalue)
    v=mp.matrix([bes[abs(n)] for n in idx]); lam=mp.mpf(0)
    for it in range(4000):
        w=M*v; new=mp.norm(w)/mp.norm(v); v=w/mp.norm(w)
        if abs(new-lam)<mp.mpf(10)**(-34): lam=new;break
        lam=new
    return mp.log(lam)+r
if __name__=="__main__":
    h=mp.mpf(sys.argv[1]); n_pts=int(sys.argv[2])
    phi=[i*h-pressure_mp(i*h) for i in range(n_pts)]
    print("phi:",[mp.nstr(x,12) for x in phi[:8]],"... last",mp.nstr(phi[-1],20),"log2",mp.nstr(mp.log(2),20))
    d=phi[:]
    for n in range(1,min(n_pts,13)):
        d=[d[i+1]-d[i] for i in range(len(d)-1)]
        sg=[(-1)**(n-1)*x for x in d]
        bad=[(i,mp.nstr(x,5)) for i,x in enumerate(sg) if x<-mp.mpf(10)**(-28)]
        print("order",n,"min signed",mp.nstr(min(sg),6),"violations",bad[:4])
