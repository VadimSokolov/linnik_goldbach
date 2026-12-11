"""Major arc approximation of r(f) in F_2[t], n=23: keep the characters of linear complexity <= k."""
import numpy as np, json
exec(open('ff_goldbach.py').read().split("t0 = time.time()")[0].replace("NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 22", "NMAX = 23"))
n = 23; N = 1 << n
r = np.load('ff_r_23.npy'); S = np.load('ff_S_23.npy'); Ah = np.load('ff_Ahat_23.npy')
irr = irreducible_table(n)
B = irr[:N].astype(float); Bh = wht(B)
In = Ah[0]; Ilow = B.sum(); E = In*Ilow/N*S; adm = S > 0
def lowcomp(k):
    us = set()
    for c in range(1 << k):          # connection coefficients c_1..c_k
        for init in range(1 << k):
            s = [(init >> i) & 1 for i in range(k)]
            for j in range(k, n):
                v = 0
                for i in range(1, k+1):
                    if (c >> (i-1)) & 1: v ^= s[j-i]
                s.append(v)
            u = 0
            for j in range(n): u |= s[j] << (n-1-j)
            us.add(u); us.add(u ^ 1)
    return np.array(sorted(us))
out = {}
for k in range(0, 9):
    us = lowcomp(k) if k > 0 else np.array([0, 1])
    mask = np.zeros(N); mask[us] = 1
    rk = wht(mask*Ah*Bh)/N
    err = (r - rk)[adm]/E[adm]
    out[k] = dict(k=k, chars=len(us), max_err=float(np.abs(err).max()), sd_err=float(err.std()), min_major=float((rk[adm]/E[adm]).min()))
    print(out[k], flush=True)
sumabs = float(np.abs(Bh).sum()/N)
minor_max = 1748.0
out['parseval'] = dict(I_n=float(In), I_low=float(Ilow), sum_abs_Bhat_over_N=sumabs, mean_main=float(E[adm].mean()))
print(out['parseval'])
json.dump(out, open('ff_major.json', 'w'), indent=1)
