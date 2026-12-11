"""Romanoff, Erdos and Crocker: odd numbers of the form p + 2^k and p + 2^a + 2^b below X = 2^28."""
import numpy as np, math, json, time
e = 28; X = 1 << e
t0 = time.time()
s = np.ones(X+1, bool); s[:2] = False; s[4::2] = False
for p in range(3, int(X**.5)+1, 2):
    if s[p]: s[p*p::2*p] = False
print('sieve', time.time()-t0, flush=True)
rep1 = np.zeros(X+1, bool)
for k in range(1, e+1):
    rep1[(1 << k):] |= s[:X+1-(1 << k)]
odd = np.arange(1, X+1, 2)
res = {}
for b in range(10, e+1, 2):
    Y = 1 << b
    o = odd[odd <= Y]
    res[b] = float(rep1[o].mean())
    print('X=2^%d density of p+2^k among odd n: %.6f (among all n: %.6f)' % (b, res[b], res[b]/2), flush=True)
# Erdos progression: n = 7629217 mod 11184810 are never p + 2^k
m, r0 = 11184810, 7629217
prog = np.arange(r0, X+1, m)
print('Erdos progression members <= X:', len(prog), 'represented:', int(rep1[prog].sum()))
# covering system check: for each k, 2^k mod the covering primes
cover = [3, 5, 7, 13, 17, 241]
print('m =', math.prod(cover), 'times 2 =', 2*math.prod(cover))
# p + 2^a + 2^b (a,b >= 1) among odd n
rep2 = rep1.copy()   # allow a = b? we use distinct sums including 2^a+2^a = 2^{a+1}
for k in range(1, e+1):
    rep2[(1 << k):] |= rep1[:X+1-(1 << k)]
not2 = odd[~rep2[odd]]
print('odd n <= 2^28 not p + 2^a + 2^b (a,b>=1):', len(not2), not2[:30])
not1 = odd[~rep1[odd]]
print('count odd not p+2^k:', len(not1), 'first', not1[:20])
json.dump(dict(density={int(k): v for k, v in res.items()}, erdos=[len(prog), int(rep1[prog].sum())], not2_count=int(len(not2)), not2_first=[int(x) for x in not2[:40]], not1_first=[int(x) for x in not1[:40]], not1_count=int(len(not1))), open('romanoff.json', 'w'), indent=1)

# Cauchy Schwarz bound of Romanoff type from the exact second moment
r = np.zeros(X+1, np.int16)
for k in range(1, e+1):
    r[(1 << k):] += s[:X+1-(1 << k)]
cs = {}
for b in [20, 24, 28]:
    Y = 1 << b
    S1 = 0; S2 = 0; pos = 0
    for c0 in range(0, Y+1, 1 << 24):
        rr = r[c0:min(Y+1, c0+(1 << 24))].astype(np.int64)
        S1 += int(rr.sum()); S2 += int((rr*rr).sum()); pos += int((rr > 0).sum())
    cs[b] = dict(S1=S1, S2=S2, cs=float(S1*S1/(Y*S2)), density_all=pos/(Y+1))
    print(b, cs[b])
C2 = 0.6601618158468696
print('limit 1/(log 2 + 2 C2 fbar) with fbar=1.92255:', 1/(math.log(2)+2*C2*1.9225460220371668))
d = json.load(open('romanoff.json')); d['cs'] = cs; json.dump(d, open('romanoff.json', 'w'), indent=1)
