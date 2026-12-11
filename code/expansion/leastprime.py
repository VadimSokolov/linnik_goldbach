"""Linnik's least prime in progressions, computed: P(q) = max_a p(q,a) for q <= 6000."""
import numpy as np, math, json, time
B = 4_000_000
s = np.ones(B+1, bool); s[:2] = False
for p in range(2, int(B**.5)+1):
    if s[p]: s[p*p::p] = False
pr = np.nonzero(s)[0]
Q = 6000
out = []
t0 = time.time()
for q in range(3, Q+1):
    res = pr % q
    u, first = np.unique(res, return_index=True)
    units = [a for a in range(q) if math.gcd(a, q) == 1]
    phi = len(units)
    mask = np.array([math.gcd(int(a), q) == 1 for a in u])
    u = u[mask]; first = first[mask]
    if len(u) < phi:
        print('missing classes for q', q); continue
    P = int(pr[first].max()); a = int(u[np.argmax(pr[first])])
    out.append((q, phi, P, a))
    if q % 1000 == 0: print(q, time.time()-t0, flush=True)
arr = np.array(out, float)
q, phi, P = arr[:, 0], arr[:, 1], arr[:, 2]
r1 = P/(phi*np.log(q)**2); r2 = P/(phi*np.log(q))**2
print('max P/(phi log^2 q)', r1.max(), 'at q', q[np.argmax(r1)], ' max P/(phi log q)^2', r2.max(), 'at', q[np.argmax(r2)])
# exponent fit of log P vs log q over q in [1000, 6000]
m = q >= 1000
c = np.polyfit(np.log(q[m]), np.log(P[m]), 1)
print('fit exponent', c[0])
big = q >= 100
print('largest P/q^2', (P/q**2)[big].max())
json.dump(dict(rows=out, max_r1=float(r1.max()), q_r1=int(q[np.argmax(r1)]), max_r2=float(r2.max()), q_r2=int(q[np.argmax(r2)]), fit=float(c[0]), mean_r1=float(r1[m].mean())), open('leastprime.json', 'w'))
