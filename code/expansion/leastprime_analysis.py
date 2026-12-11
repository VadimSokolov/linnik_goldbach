import numpy as np, json, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 8, 'font.family': 'serif'})
d = json.load(open('leastprime.json'))
a = np.array(d['rows'], float); q, phi, P, A = a.T
lq = np.log(q)
r1 = P/(phi*lq**2); r2 = P/(phi*lq)**2; r0 = P/(phi*lq)
out = {}
for lo in [100, 1000, 3000]:
    m = q >= lo
    i = np.argmax(r1*m)
    out[lo] = dict(max_r1=float(r1[m].max()), q_at=int(q[i]), P_at=int(P[i]), a_at=int(A[i]), mean_r1=float(r1[m].mean()), max_r2=float(r2[m].max()), max_r0=float(r0[m].max()), mean_r0=float(r0[m].mean()))
    print(lo, out[lo])
m = q >= 1000
for name, y in [('phi log q', r0), ('phi log^2 q', r1)]:
    c = np.polyfit(np.log(q[m]), np.log(y[m]), 1); print('slope of', name, c[0])
c = np.polyfit(np.log(q[m]), np.log(P[m]), 1); print('exponent', c[0])
# records of P(q)
rec = []; best = 0
for qi, Pi, ai in zip(q, P, A):
    if Pi > best: best = Pi; rec.append((int(qi), int(Pi), int(ai)))
print('records', rec[-12:])
# primes vs composite moduli
pm = np.array([all(int(qq) % k for k in range(2, int(qq**.5)+1)) for qq in q])
print('mean r0 prime q>=1000', r0[m & pm].mean(), 'composite', r0[m & ~pm].mean())
fig, ax = plt.subplots(1, 2, figsize=(4.6, 2.3))
ax[0].loglog(q, P, '.', color='#2b6cb0', ms=0.6); qq = np.linspace(3, 6000, 100)
ax[0].loglog(qq, qq*np.log(qq)**2, '--', color='#c05621', lw=0.7); ax[0].set_xlabel('$q$'); ax[0].set_ylabel('$P(q)=\\max_a p(q,a)$')
ax[1].plot(q[q >= 100], r0[q >= 100], '.', color='#2b6cb0', ms=0.6); ax[1].set_xlabel('$q$'); ax[1].set_ylabel('$P(q)/(\\varphi(q)\\log q)$')
plt.tight_layout(); plt.savefig('../../figures/leastprime.pdf'); plt.close()
json.dump(dict(stats={str(k): v for k, v in out.items()}, exponent=float(c[0]), records=rec[-12:], prime_vs_comp=[float(r0[m & pm].mean()), float(r0[m & ~pm].mean())]), open('leastprime_summary.json', 'w'), indent=1)
