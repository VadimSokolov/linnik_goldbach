"""Independent lower bound for R0 grouped by the order n of 2:
R0 = sum_n h(n)/n,  h(n) = sum over odd squarefree d with ord_d(2) = n of f(d),
sum over m | n of h(m) = g(n) = product over primes p | 2^n - 1 of (p-1)/(p-2).
Exact rational arithmetic; every h(n) is nonnegative, so partial sums are lower bounds."""
from fractions import Fraction as F
from sympy import factorint, divisors, mobius
import sys, time
NMAX=int(sys.argv[1]); g={}; t=time.time()
tot=F(0); 
for n in range(1,NMAX+1):
    fac=factorint(2**n-1)
    gg=F(1)
    for p in fac: gg*=F(p-1,p-2)
    g[n]=gg
    h=sum(mobius(n//m)*g[m] for m in divisors(n))
    assert h>=0
    tot+=h/n
    if n%10==0 or n==NMAX: print(n, f"{float(tot):.10f}", round(time.time()-t,1), flush=True)
