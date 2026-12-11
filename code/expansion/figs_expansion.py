import numpy as np, json, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "figures")
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
# 1. E(lambda)
d = np.load('pressure_E.npy')
plt.figure(figsize=(4.6, 2.6))
plt.plot(d[:, 0], d[:, 1], '-o', color='#2b6cb0', ms=3, label='exact exponent $E(\\lambda)$')
plt.plot(d[:, 0], d[:, 0]**2/np.log(2), '--', color='#c05621', lw=0.8, label='Gaussian $\\lambda^2/\\log 2$')
plt.axhline(0.5, color='#a0aec0', lw=0.6); plt.axvline(0.7163436, color='#a0aec0', lw=0.6, ls=':')
plt.plot([0.722428, 0.863665], [0.5, 109/154], 'x', color='#c05621', ms=6, label='Heath Brown and Puchta bounds')
plt.xlabel('$\\lambda$'); plt.ylabel('$E(\\lambda)$'); plt.legend(frameon=False); plt.tight_layout()
plt.savefig(os.path.join(FIG, 'pressure_E.pdf')); plt.close()
# 2. F2 Goldbach: min ratio and sd
r = json.load(open('ff_results.json'))
ns = sorted(int(k) for k in r)
mn = [r[str(n)]['minratio'] for n in ns]; sd = [r[str(n)]['sd'] for n in ns]
fig, ax = plt.subplots(1, 2, figsize=(4.6, 2.3))
ax[0].plot(ns, mn, '-o', color='#2b6cb0', ms=3); ax[0].set_xlabel('degree $n$'); ax[0].set_ylabel('smallest $r(f)/E(f)$')
ax[1].semilogy(ns, sd, '-o', color='#2b6cb0', ms=3, label='observed'); ax[1].semilogy(ns, [0.22*n*2**(-n/2) for n in ns], '--', color='#c05621', lw=0.8, label='$0.22\\,n\\,2^{-n/2}$')
ax[1].set_xlabel('degree $n$'); ax[1].set_ylabel('standard deviation'); ax[1].legend(frameon=False)
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'ff_goldbach.pdf')); plt.close()
# 3. F2 comet at n=23
rr = np.load('ff_r_23.npy'); S = np.load('ff_S_23.npy')
adm = S > 0
from math import log
In, Ilow = 364722.0, 401428.0
E = In*Ilow/2**23*S
plt.figure(figsize=(4.6, 2.4))
z = rr[adm]/E[adm]
plt.hist(z, bins=200, color='#2b6cb0')
plt.xlabel('$r(f)/E(f)$, all $f$ of degree $23$ divisible by $t(t+1)$'); plt.ylabel('count'); plt.tight_layout()
plt.savefig(os.path.join(FIG, 'ff_hist.pdf')); plt.close()
# 4. major arc approximation
m = json.load(open('ff_major.json'))
ks = list(range(9))
plt.figure(figsize=(4.6, 2.4))
plt.semilogy(ks, [m[str(k)]['max_err'] for k in ks], '-o', color='#2b6cb0', ms=3, label='largest error')
plt.semilogy(ks, [m[str(k)]['sd_err'] for k in ks], '--s', color='#c05621', ms=3, label='standard deviation of error')
plt.xlabel('major arcs: characters of linear complexity at most $k$'); plt.ylabel('relative error'); plt.legend(frameon=False)
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'ff_major.pdf')); plt.close()
# 5. ternary
t = np.load('ternary_data.npz'); sp = np.load('ternary_spec.npz')
xs = t['xs']; mm = xs >= 1e3
fig, ax = plt.subplots(2, 1, figsize=(4.6, 4.2))
ax[0].semilogx(xs[mm], t['Dn'][mm], '-', color='#1f3a68', lw=0.6, label='primes')
ax[0].semilogx(xs[mm], t['Hn'][mm], '--', color='#c05621', lw=0.6, label='1500 zeros')
ax[0].set_ylabel('normalized ternary error'); ax[0].legend(frameon=False)
ax[1].plot(sp['fr'], sp['amp']/sp['amp'].max(), '-', color='#1f3a68', lw=0.6)
g = np.load('../gammas.npy')
for gg in g[g < 40]: ax[1].axvline(gg, color='#a0aec0', ls=':', lw=0.6)
ax[1].set_xlabel('frequency in $\\log x$'); ax[1].set_ylabel('amplitude')
plt.tight_layout(); plt.savefig(os.path.join(FIG, 'ternary.pdf')); plt.close()
# 6. X_RH law
x = np.load('xrh.npz')
plt.figure(figsize=(4.6, 2.6))
plt.plot(x['xs'], x['f'], '-', color='#1f3a68', lw=0.9, label='Fourier inversion')
plt.plot(x['mid'], x['hist'], '.', color='#2b6cb0', ms=2, label='simulation, $4\\cdot10^5$ draws')
plt.xlabel('$x$'); plt.ylabel('density of $X_{\\mathrm{RH}}$'); plt.legend(frameon=False); plt.tight_layout()
plt.savefig(os.path.join(FIG, 'xrh.pdf')); plt.close()
print('ok')
