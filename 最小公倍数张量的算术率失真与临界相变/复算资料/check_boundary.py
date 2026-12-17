"""Finite tests of the shell formula and the divisor decomposition in Paper I.
All comparisons are exact. They do not test a limiting constant.
"""
import json
from math import gcd,lcm,prod,isqrt
from fractions import Fraction as Q
from itertools import product

def prime(n):
    return n>1 and all(n%j for j in range(2,isqrt(n)+1))
def divisors(n):
    return [i for i in range(1,n+1) if n%i==0]
def weight(D):
    return sum(gcd(*x) for x in product(D,repeat=3))

flags = [0,0]
maxprime = Q(0)
mincomp = Q(10**9)
s1 = s2 = 0
for n in range(2,257):
    # Scale the whole shell by an exact common denominator.
    v = lcm(*range(1,n+1))
    edge = [v//lcm(i,n) for i in range(1,n)]
    face = sum((v//lcm(j,n,i))**2 for i in range(1,n) for j in range(1,n))
    J = 1+3*Q(n*n*(face+sum(j*j for j in edge)),v*v)
    k = n-1
    s1 += Q(1,k*k)
    s2 += 2*sum(Q(1,lcm(i,k)**2) for i in range(1,k))+Q(1,k*k)
    if n<4:
        continue
    assert (J < 19) == prime(n)
    if prime(n):
        assert J == 1+3*(s1+s2)
        maxprime = max(maxprime,J)
    else:
        assert J>=21 and (J==21)==(n==4)
        mincomp = min(mincomp,J)
    flags[int(prime(n))] += 1

# Two independent computations of the complete-period average.
averages = {}
for P in range(2,14):
    M = lcm(*range(1,P+1))
    W = {b:weight([i for i in divisors(b) if i<=P]) for b in divisors(M)}
    value = sum(Q(1,W[gcd(m,M)]) for m in range(1,M+1,2))/M
    primes = [p for p in range(2,P+1) if prime(p)]
    mass = sum(Q(prod(Q(p-1,p) for p in primes if (M//b)%p==0),b*W[b])
               for b in W if b%2)
    assert value==mass
    averages[str(P)] = str(value)

# Verify the exceptional-factor decomposition. Work with prime multiplicity.
count = pairs = 0
for b in range(3,3001,2):
    D = divisors(b)
    big = max(p for p in D if prime(p))
    for P in (8,11,16,25,27,40,64,80,100,121,169,200):
        if not big<=P<b:
            continue
        elig = [a for a in D if a<=P]
        assert max(elig)**2>P
        if max(elig)**3>=P*P:
            continue
        count += 1
        high = []
        t = b
        for p in reversed(D):
            if p**3>P and prime(p):
                while t%p == 0:
                    high.append(p)
                    t//=p
        q,r = high[:2]
        assert q*r>P and (q*t)**3<P*P
        assert weight(elig) >= q*weight(divisors(t))
        if len(high)==2 and q!=r:
            assert set(elig)=={v*w for v in divisors(t) for w in (1,q,r)}
            rem=weight(elig)-(q+r)*weight(divisors(t))
            assert 0<=rem<=t*len(elig)**3
            pairs+=1
assert pairs>0 and flags==[201,52]
print(json.dumps(dict(comp_and_prime=flags, max_prime_floor_millionths=int(10**6*maxprime),
    min_composite=str(mincomp), periodic_means=averages, exceptional=count, pairs=pairs), indent=2))
