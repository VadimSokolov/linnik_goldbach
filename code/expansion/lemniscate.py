# Taylor coefficients of sl(z): sl''=-2 sl^3, sl(0)=0, sl'(0)=1. A_n = n! c_n.
from fractions import Fraction
from math import factorial
NMAX=202
c=[Fraction(0)]*(NMAX+3); c[1]=Fraction(1)
# need cube series progressively
for k in range(NMAX):
    # coefficient of z^k in sl^3
    cube=Fraction(0)
    for i in range(1,k+1):
        if c[i]==0: continue
        for j in range(1,k-i+1):
            if c[j]==0 or c[k-i-j]==0: continue
            cube+=c[i]*c[j]*c[k-i-j]
    c[k+2]=-2*cube/((k+2)*(k+1))
A={n:int(c[n]*factorial(n)) for n in range(1,NMAX+1) if c[n]!=0}
print([A[n] for n in (1,5,9,13,17)])
def v(x,p):
    e=0
    while x%p==0: x//=p;e+=1
    return e
for n in (17,49,101,201):
    print(n,[(p,v(A[n],p),round(n*p/(p*p-1),1)) for p in (3,7,11)],[v(A[n],p) for p in (5,13)])
print('157|A101',A[101]%157==0)
