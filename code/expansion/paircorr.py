"""Pair correlation of zeta zeros (first 1500) and of the family of Dirichlet L zeros (q <= 60, |gamma| <= 30)."""
import numpy as np, json, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
g = np.load('../gammas.npy')
w = g/(2*np.pi)*np.log(g/(2*np.pi*np.e))     # unfolded
d = []
for i in range(len(w)):
    j = i+1
    while j < len(w) and w[j]-w[i] < 3: d.append(w[j]-w[i]); j += 1
d = np.array(d)
bins = np.linspace(0, 3, 31); h, _ = np.histogram(d, bins); mid = (bins[1:]+bins[:-1])/2
h = h/(len(w)*(bins[1]-bins[0]))
mont = 1-(np.sin(np.pi*mid)/(np.pi*mid))**2
sp = np.diff(w); 
# family: unfold each character's zeros with density log(q|t|/(2 pi))/(2 pi)
res = json.load(open('lfamily.json'))
dl = []; nchar = 0; spl = []
for r in res:
    q = r['q']; z = np.sort(np.array(r['zeros']))
    if r['real']: z = np.sort(np.concatenate([z, -z]))
    z = z[np.abs(z) > 0.0]
    # unfold by N(t) smooth: theta(t)/pi
    from scipy.special import loggamma
    a = r['parity']
    th = lambda t: (t/2*np.log(q/np.pi) + np.imag(loggamma((0.5+a+1j*t)/2)))/np.pi
    u = th(z); nchar += 1
    for i in range(len(u)):
        j = i+1
        while j < len(u) and u[j]-u[i] < 3: dl.append(u[j]-u[i]); j += 1
    spl += list(np.diff(u))
dl = np.array(dl); nz = sum(len(r['zeros'])*(2 if r['real'] else 1) for r in res)
hl, _ = np.histogram(dl, bins); hl = hl/(nz*(bins[1]-bins[0]))
# spacing distributions vs GUE Wigner surmise
spl = np.array(spl)
def wig(s): return 32/np.pi**2*s**2*np.exp(-4*s**2/np.pi)
fig, ax = plt.subplots(1, 2, figsize=(4.8, 2.4))
ax[0].bar(mid, h, width=0.09, color='#2b6cb0', alpha=0.75, label='$\\zeta$, 1500 zeros')
ax[0].plot(mid, hl, 'o', color='#c05621', ms=3, label='$L(s,\\chi)$, $q\\leq60$')
uu = np.linspace(0.001, 3, 300); ax[0].plot(uu, 1-(np.sin(np.pi*uu)/(np.pi*uu))**2, color='#1a202c', lw=1, label='Montgomery')
ax[0].set_xlabel('normalized difference'); ax[0].legend(frameon=False, fontsize=6)
ax[1].hist(np.diff(w), bins=40, range=(0, 3), density=True, color='#2b6cb0', alpha=0.6, label='$\\zeta$')
ax[1].hist(spl, bins=40, range=(0, 3), density=True, histtype='step', color='#c05621', lw=1.2, label='$L$ family')
ax[1].plot(uu, wig(uu), color='#1a202c', lw=1, label='GUE surmise')
ax[1].set_xlabel('normalized spacing'); ax[1].legend(frameon=False, fontsize=6)
plt.tight_layout(); plt.savefig('../../figures/paircorr.pdf'); plt.close()
err_z = float(np.sqrt(np.mean((h-mont)**2))); err_l = float(np.sqrt(np.mean((hl-mont)**2)))
small_z = float(np.mean(np.diff(w) < 0.25)); small_l = float(np.mean(spl < 0.25))
from scipy.integrate import quad
wsmall = quad(wig, 0, 0.25)[0]
out = dict(rms_zeta=err_z, rms_family=err_l, frac_small_zeta=small_z, frac_small_family=small_l, gue_small=wsmall, nz_family=int(nz), nchar=nchar, mean_sp_family=float(spl.mean()), sd_sp_family=float(spl.std()), sd_sp_zeta=float(np.diff(w).std()))
print(out); json.dump(out, open('paircorr.json', 'w'), indent=1)
