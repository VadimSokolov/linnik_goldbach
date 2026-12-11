import numpy as np, math, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.special import loggamma
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
X = 2_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
ind = np.zeros(X+1); ind[pr[pr > 2]] = 1
L = 1 << int(np.ceil(np.log2(2*X+2)))
g2 = np.rint(np.fft.irfft(np.fft.rfft(ind, L)**2, L)[:X+1])   # ordered pairs of odd primes
n = np.arange(4, X+1, 2); y = g2[n]
cls = np.where(n % 15 == 0, 0, np.where(n % 3 == 0, 1, np.where(n % 5 == 0, 2, 3)))
cols = ['#c05621', '#c9a24b', '#2f855a', '#2b6cb0']; labs = ['$15\\mid n$', '$3\\mid n$, $5\\nmid n$', '$5\\mid n$, $3\\nmid n$', '$(n,15)=1$']
fig, ax = plt.subplots(figsize=(4.8, 3.0))
idx = np.random.default_rng(1).permutation(len(n))[:120000]
for k in [3, 2, 1, 0]:
    m = idx[cls[idx] == k]
    ax.scatter(n[m], y[m], s=0.15, color=cols[k], label=labs[k], rasterized=True)
ax.set_xlabel('even $n$'); ax.set_ylabel('ordered representations $n=p+q$'); 
lg = ax.legend(frameon=False, markerscale=12, fontsize=6, loc='upper left')
plt.tight_layout(); plt.savefig('../../figures/comet_color.pdf', dpi=400); plt.close()
# band statistics: mean of g2(n) log^2 n / n by class, and ratio to singular series
C2 = 0.6601618158468696
def S(nn):
    v = 2*C2; m = nn
    while m % 2 == 0: m //= 2
    p = 3
    while p*p <= m:
        if m % p == 0:
            v *= (p-1)/(p-2)
            while m % p == 0: m //= p
        p += 2
    if m > 2: v *= (m-1)/(m-2)
    return v
sel = n[n > 10**6][::49]
band = {}
for k in range(4):
    mm = sel[(np.where(sel % 15 == 0, 0, np.where(sel % 3 == 0, 1, np.where(sel % 5 == 0, 2, 3)))) == k]
    vals = g2[mm]*np.log(mm)**2/mm
    band[labs[k]] = dict(mean=float(vals.mean()), sd=float(vals.std()), mean_S=float(np.mean([S(int(v)) for v in mm])))
print(band)
json.dump(band, open('comet_bands.json', 'w'), indent=1)
# atlas of Thorin atoms of the family
res = json.load(open('lfamily.json'))
fig, ax = plt.subplots(figsize=(4.8, 3.0))
for r in res:
    z = np.array(r['zeros']); q = r['q']
    if r['real']: z = np.concatenate([z, -z])
    c = '#7b2d0a' if r['real'] else ('#3182ce' if r['parity'] == 1 else '#68d391')
    ax.scatter(np.full(len(z), q)+np.random.default_rng(q).uniform(-0.3, 0.3, len(z)), z**2, s=0.4, color=c, rasterized=True)
ax.set_yscale('symlog', linthresh=1); ax.set_xlabel('conductor $q$'); ax.set_ylabel('atom $t=\\gamma^2$')
ax.scatter([], [], color='#7b2d0a', label='real characters'); ax.scatter([], [], color='#3182ce', label='complex, odd'); ax.scatter([], [], color='#68d391', label='complex, even')
ax.legend(frameon=False, fontsize=6, loc='lower right')
plt.tight_layout(); plt.savefig('../../figures/atlas.pdf', dpi=400); plt.close()
# Stieltjes transforms S_U(s) for zeta and for the characters mod 3, 4 (from zeros) on s in [0, 400]
gz = np.load('../gammas.npy')
ss = np.linspace(0, 600, 400)
fig, ax = plt.subplots(figsize=(4.8, 2.6))
ax.plot(ss, [np.sum(1/(gz**2+t)) for t in ss], color='#1f3a68', label='$\\zeta$')
Z = np.load('../L_zeros.npz')
for k, c in zip(Z.files, ['#c05621', '#2f855a']):
    g = Z[k]; ax.plot(ss, [np.sum(1/(g**2+t)) for t in ss], color=c, label='$L(s,\\%s)$' % k.replace('_', '_{').replace('chi', 'chi') + '}' if False else k.replace('chi_', '$\\chi_{') + '}$')
ax.set_xlabel('$s$'); ax.set_ylabel('$S_U(s)$, truncated'); ax.legend(frameon=False, fontsize=7)
plt.tight_layout(); plt.savefig('../../figures/stieltjes.pdf'); plt.close()
print('ok')
