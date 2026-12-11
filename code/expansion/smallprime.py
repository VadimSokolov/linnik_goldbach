"""Goldbach with a small prime: p_min(N) = least prime p with N - p prime, even N <= X."""
import numpy as np, json, math, time
X = 200_000_000
s = np.ones(X+1, bool); s[:2] = False
for p in range(2, int(X**.5)+1):
    if s[p]: s[p*p::p] = False
N = np.arange(6, X+1, 2)
pmin = np.zeros(len(N), np.int32)
todo = np.ones(len(N), bool)
t0 = time.time()
for p in range(3, 20000):
    if not s[p]: continue
    idx = np.nonzero(todo)[0]
    if len(idx) == 0: break
    ok = s[N[idx]-p]
    hit = idx[ok]
    pmin[hit] = p; todo[hit] = False
print('done', time.time()-t0, 'remaining', todo.sum(), flush=True)
rec = []; best = 0
for i in np.nonzero(pmin > 0)[0]:
    pass
# records via running max
rm = np.maximum.accumulate(pmin)
ch = np.nonzero(np.diff(np.concatenate([[0], rm])) > 0)[0]
rec = [(int(N[i]), int(pmin[i])) for i in ch]
print('records', rec[-15:])
logs = {}
for P in [3, 5, 7, 11, 13, 19, 31, 61, 101, 199, 307, 401, 503]:
    m = N >= 10**7
    logs[P] = float((pmin[m] > P).mean())
print('tail P(pmin > P) for N in [1e7, 2e8]', logs)
print('mean pmin', pmin.mean(), 'mean for N>=1e8', pmin[N >= 10**8].mean())
json.dump(dict(records=rec, tail=logs, mean=float(pmin.mean()), mean_big=float(pmin[N >= 10**8].mean())), open('smallprime.json', 'w'), indent=1)
np.save('smallprime_pmin.npy', pmin[::1000])
