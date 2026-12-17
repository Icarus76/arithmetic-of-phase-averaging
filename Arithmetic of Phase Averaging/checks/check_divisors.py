"""Exact finite checks for the full divisor model in Paper 0."""
import json
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm, prod

def mu(n):
    sign = 1
    for i in range(2,n+1):
        if n % i == 0:
            n //= i
            if n % i == 0:
                return 0
            sign = -sign
    return sign

def valuation(n,p):
    k = 0
    while n%p == 0:
        n //= p
        k += 1
    return k

assert __debug__
checks = families = 0
for m in range(1,121):
    D = [q for q in range(1,m+1) if m%q == 0]
    primes = [p for p in D if p>1 and all(p%r for r in D if 1<r<p)]
    coeff = [mu(q) for q in D]
    hit = [[int(n%q == 0) for q in D] for n in range(1,m+1)]
    f = [sum(c*j for c,j in zip(coeff,row)) for row in hit]
    assert f == [int(gcd(n,m)==1) for n in range(1,m+1)]
    assert Q(sum(j*j for j in f),m) == prod(Q(p-1,p) for p in primes)
    for labels in product(D,repeat=3):
        den = prod(p**max(valuation(q,p) for q in labels) for p in primes)
        assert den == lcm(*labels)
        assert m == den*sum(all(n%q==0 for q in labels) for n in range(1,m+1))
        checks += 1
    if len(D) <= 9:
        # Solve the triangular system independently on each list of labels.
        for bits in product([0,1],repeat=len(D)-1):
            enabled = [q for q,y in zip(D,(1,)+bits) if y]
            c = {1:1}
            for q in enabled[1:]:
                c[q] = -sum(c[r] for r in c if q%r==0)
            exact = all(sum(c[r] for r in c if d%r==0)==(d==1) for d in D)
            assert exact == all(mu(q)==0 or q in enabled for q in D)
            families += 1
def energy(u,v):
    return Q(2+2*(1+u)**2+(1+v)**2+(1+u+v)**2,6)
assert energy(-Q(4,5),-Q(3,5)) == Q(2,5)
assert min(energy(u,v) for u,v in product(range(-5,6),repeat=2)) == Q(1,2)
print(json.dumps(dict(moduli=120, triples=checks, subfamilies=families,
    modulus_six=["1/3","2/5","1/2"]),indent=2))
