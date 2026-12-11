import numpy as np, json, math
import mpmath as mp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
exec(open('lfast.py').read().split("if __name__")[0])
res = json.load(open('lfamily.json'))
T = 30.0
rows = []
for r in res:
    q = r['q']; z = np.array(r['zeros'])
    if r['real']:
        allz = np.concatenate([z, -z])
    else:
        allz = z
    cnt = int(np.sum(np.abs(allz) <= T))
    # smooth count: N(T) = (1/pi) [theta(T) - theta(-T)] + 1 approx; theta(t) = (t/2) log(q/pi) + Im log Gamma((1/2+a+it)/2)
    a = r['parity']
    th = lambda t: t/2*np.log(q/np.pi) + np.imag(loggamma((0.5+a+1j*t)/2))
    smooth = (th(T) - th(-T))/np.pi
    gmin = float(np.min(np.abs(allz)))
    rows.append(dict(q=q, a=a, real=r['real'], count=cnt, smooth=float(smooth), gmin=gmin, values=r['values']))
rows = np.array(rows, dtype=object)
dev = np.array([r['count'] - r['smooth'] for r in rows])
print('characters', len(rows), 'zeros', sum(r['count'] for r in rows))
print('count - smooth: mean %.3f, sd %.3f, min %.3f, max %.3f' % (dev.mean(), dev.std(), dev.min(), dev.max()))
for a in [0, 1]:
    d = np.array([r['count']-r['smooth'] for r in rows if r['a'] == a]); print('parity', a, d.mean(), len(d))
# lowest zeros
qs = sorted(set(r['q'] for r in rows))
low = {q: min(r['gmin'] for r in rows if r['q'] == q) for q in qs}
nchar = {q: sum(1 for r in rows if r['q'] == q) for q in qs}
xs = np.array([r['gmin']*np.log(r['q']/np.pi)/(2*np.pi) for r in rows])
print('normalized lowest zero: mean', xs.mean(), 'sd', xs.std(), 'min', xs.min())
glob = min(rows, key=lambda r: r['gmin']); print('lowest zero overall', glob['q'], glob['gmin'])
# real characters: L(1,chi), first zero, positivity on (0,1)
real = [r for r in rows if r['real']]
tab = []
for r in real:
    q = r['q']; vals = np.array([complex(*v) for v in r['values']]).real
    L1 = float(-sum(vals[b]*mp.digamma(mp.mpf(b)/q) for b in range(1, q) if vals[b] != 0)/q)
    sig = np.linspace(0.02, 0.98, 49)
    Ls = [float(np.real(sum(vals[b]*hurwitz(np.array([sg+0j]), b/q)[0] for b in range(1, q) if vals[b] != 0)*q**(-sg))) for sg in sig]
    tab.append(dict(q=q, a=r['a'], L1=L1, g1=r['gmin'], minL=float(min(Ls))))
tab.sort(key=lambda t: t['q'])
for t in tab: print(t)
c = np.corrcoef([t['L1'] for t in tab], [t['g1']*np.log(t['q']/np.pi)/(2*np.pi) for t in tab])[0, 1]
print('corr L(1) vs normalized first zero', c)
json.dump(dict(nchar=len(rows), nzeros=int(sum(r['count'] for r in rows)), dev=[float(dev.mean()), float(dev.std()), float(dev.min()), float(dev.max())],
               low={int(q): low[q] for q in qs}, nchar_q={int(q): nchar[q] for q in qs}, norm_low=[float(xs.mean()), float(xs.std()), float(xs.min())],
               lowest=[glob['q'], glob['gmin']], real=tab, corr=float(c)), open('lfamily_summary.json', 'w'), indent=1)
fig, ax = plt.subplots(1, 2, figsize=(4.6, 2.3))
ax[0].plot(qs, [low[q] for q in qs], '.', color='#2b6cb0', ms=4)
qq = np.linspace(3, max(qs), 200); ax[0].plot(qq, 2*np.pi/np.log(qq/np.pi)*0.5, '--', color='#c05621', lw=0.7)
ax[0].set_xlabel('modulus $q$'); ax[0].set_ylabel('lowest $|\\gamma|$ over $\\chi$ mod $q$')
ax[1].hist(xs, bins=30, color='#2b6cb0'); ax[1].set_xlabel('normalized lowest zero'); ax[1].set_ylabel('characters')
plt.tight_layout(); plt.savefig('../../figures/lfamily.pdf'); plt.close()
