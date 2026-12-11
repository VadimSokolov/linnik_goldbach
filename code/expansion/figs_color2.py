import numpy as np, json, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
C = ['#1f3a68', '#2b6cb0', '#c05621', '#c9a24b', '#2f855a', '#805ad5']
# 1. Linnik constant records
rec = [('Pan 1957', 1957, 10000), ('Chen 1965', 1965, 777), ('Jutila 1970', 1970, 550), ('Chen 1977', 1977, 168), ('Jutila 1977', 1977, 80),
       ('Graham 1981', 1981, 20), ('Chen 1979', 1979, 17), ('Chen and Liu 1989', 1989, 13.5), ('Wang 1991', 1991, 8), ('Heath Brown 1992', 1992, 5.5), ('Xylouris 2011', 2011, 5.18), ('Xylouris 2011, diss.', 2011, 5), ('Zhao 2026, preprint', 2026, 5), ('Naslund 2026, preprint', 2026, 3.99)]
fig, ax = plt.subplots(figsize=(4.8, 2.7))
ys = [r[2] for r in rec]
cols = [C[2] if 'Heath' in r[0] else (C[3] if '2026' in r[0] else C[1]) for r in rec]
ax.bar(range(len(rec)), ys, color=cols)
ax.set_yscale('log'); ax.set_xticks(range(len(rec))); ax.set_xticklabels([r[0] for r in rec], rotation=60, ha='right', fontsize=6)
ax.axhline(2, color=C[4], lw=1, ls='--'); ax.text(0.2, 2.25, 'GRH: $2+\\varepsilon$', color=C[4], fontsize=7)
ax.axhline(1, color=C[5], lw=1, ls=':'); ax.text(0.2, 0.75, 'conjecture: $1+\\varepsilon$', color=C[5], fontsize=7)
ax.set_ylabel('Linnik exponent $\\ell$'); ax.set_ylim(0.6, 2e4)
plt.tight_layout(); plt.savefig('../../figures/linnik_records.pdf'); plt.close()
# 2. empirical K bars
fig, ax = plt.subplots(figsize=(4.8, 2.5))
Ks = [0, 1, 2, 3, 4]
data = {}
for e in [16, 18, 20, 22]:
    d = json.load(open('empirical_K.json' if e == 20 else f'empirical_K_{e}.json'))
    data[e] = [v['ratio'] for v in d.values() if v['P'] == 64 and v['K'] in Ks]
w = 0.2
for i, e in enumerate([16, 18, 20, 22]):
    ax.bar(np.arange(5)+(i-1.5)*w, data[e], w, color=C[i], label=f'$N=2^{{{e}}}$')
ax.axhline(1, color='#1a202c', lw=0.8); ax.set_yscale('log'); ax.set_xticks(range(5)); ax.set_xticklabels([f'$K={k}$' for k in Ks])
ax.set_ylabel('minor arc bound / $\\min R_K(n)$'); ax.legend(frameon=False, fontsize=6, ncol=2)
plt.tight_layout(); plt.savefig('../../figures/empirical_K.pdf'); plt.close()
# 3. dispersion ratio by range
d = json.load(open('dispersion.json'))
fig, ax = plt.subplots(figsize=(4.8, 2.3))
labs = list(d['blocks'].keys()); sds = [d['blocks'][k]['sd'] for k in labs]; mins = [d['blocks'][k]['min'] for k in labs]; maxs = [d['blocks'][k]['max'] for k in labs]
x = np.array([float(k) for k in labs])
ax.fill_between(x, mins, maxs, color='#bee3f8', label='range of ratio')
ax.plot(x, [d['blocks'][k]['mean'] for k in labs], 'o-', color=C[0], label='mean')
ax.plot(x, [1+s for s in sds], '--', color=C[2], label='mean $\\pm$ sd'); ax.plot(x, [1-s for s in sds], '--', color=C[2])
ax.set_xscale('log'); ax.set_xlabel('$n$'); ax.set_ylabel('$R(n)/(\\pi C(n)\\pi(n))$'); ax.legend(frameon=False, fontsize=6)
plt.tight_layout(); plt.savefig('../../figures/dispersion.pdf'); plt.close()
print('ok')
