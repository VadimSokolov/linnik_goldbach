import json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
d = json.load(open('bv_parity.json'))
fig, ax = plt.subplots(1, 2, figsize=(4.8, 2.4))
for key, c, lab in [('BV_1000000', '#2b6cb0', '$x=10^6$'), ('BV_10000000', '#c05621', '$x=10^7$')]:
    r = d[key]; Q = [t['Q'] for t in r]
    ax[0].loglog(Q, [t['BV_over_x'] for t in r], 'o-', color=c, ms=3, label=lab)
    ax[1].semilogx(Q, [t['BDH_over_QxlogQ'] for t in r], 'o-', color=c, ms=3, label=lab)
ax[0].set_xlabel('$Q$'); ax[0].set_ylabel('$\\sum_{q\\leq Q}\\max_a|E(x;q,a)|/x$'); ax[0].legend(frameon=False)
ax[1].set_xlabel('$Q$'); ax[1].set_ylabel('$\\sum_q\\sum_a|E|^2/(Qx\\log Q)$'); ax[1].legend(frameon=False)
plt.tight_layout(); plt.savefig('../../figures/bv.pdf'); plt.close()
P = d['parity']
fig, ax = plt.subplots(figsize=(4.8, 2.4))
labels = [f"$N={t['N']}$" for t in P]
o1 = np.array([t['Omega']['1'] for t in P]); o2 = np.array([t['Omega']['2'] for t in P]); o3 = np.array([t['Omega']['3'] for t in P])
tot = o1+o2+o3
x = np.arange(len(P))
ax.bar(x, o1/tot, color='#2b6cb0', label='primes, $\\Omega=1$')
ax.bar(x, o2/tot, bottom=o1/tot, color='#c05621', label='$\\Omega=2$')
ax.bar(x, o3/tot, bottom=(o1+o2)/tot, color='#c9a24b', label='$\\Omega=3$')
ax.set_xticks(x); ax.set_xticklabels(labels, rotation=25, fontsize=6); ax.set_ylabel('share of survivors'); ax.legend(frameon=False, fontsize=6, loc='lower right')
plt.tight_layout(); plt.savefig('../../figures/parity.pdf'); plt.close()
print('ok')
