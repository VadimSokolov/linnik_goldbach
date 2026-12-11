"""A(k) = sum over odd squarefree e>1 of pi_k(e)/phi(e)^2,
pi_k(e) = sum over t coprime to e of |hhat_e(t)|^(2k),
hhat_e(t) = (1/ord) sum_{h in <2> mod e} exp(2 pi i t h / e).
All terms are positive, so partial sums are lower bounds."""
import sys, numpy as np, scipy.fft as sf, time
def run(D,ks=(1,2,3,4,5,6),checkpoints=None):
    spf=np.zeros(D+1,dtype=np.int64)
    for p in range(2,D+1):
        if spf[p]==0: spf[p::p][spf[p::p]==0]=p
    part={k:0.0 for k in ks}; r0=0.0; out=[]
    cps=sorted(checkpoints or [D]); ci=0
    for e in range(3,D+1,2):
        while ci<len(cps) and e>cps[ci]:
            out.append((cps[ci],r0,dict(part))); ci+=1
        # factor, test squarefree
        m=e; ps=[]; ok=True
        while m>1:
            p=spf[m]; m//=p
            if m%p==0: ok=False;break
            ps.append(p)
        if not ok: continue
        phi=1; f=1.0
        for p in ps: phi*=p-1; f/=(p-2)
        ind=np.zeros(e); x=1; n=0
        while True:
            ind[x]=1; n+=1; x=(2*x)%e
            if x==1: break
        r0+=f/n
        H=sf.fft(ind)
        a=(H.real**2+H.imag**2)/(n*n)
        mask=np.ones(e,dtype=bool)
        for p in ps: mask[::p]=False
        a=a[mask]
        pw=a.copy()
        for k in range(1,max(ks)+1):
            if k in part: part[k]+=pw.sum()/phi**2
            pw*=a
    out.append((D,r0,dict(part)))
    return out
if __name__=="__main__":
    D=int(sys.argv[1]); t=time.time()
    cps=[c for c in (1000,3000,10000,30000,100000,200000,300000,500000) if c<=D]
    if D not in cps: cps.append(D)
    res=run(D,checkpoints=cps)
    with open(sys.argv[2],'w') as fh:
        fh.write("D,R0_partial_plus_1,A1,A2,A3,A4,A5,A6\n")
        for D_,r0,p in res:
            fh.write(f"{D_},{1+r0:.10f},"+",".join(f"{p[k]:.12f}" for k in range(1,7))+"\n")
    print(open(sys.argv[2]).read(), time.time()-t)
