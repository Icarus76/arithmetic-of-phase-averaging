"""Paper III. An exact certificate for the additional paired sieve.
No tables of primes or floating point estimates are used.
"""
from fractions import Fraction as F
from math import factorial
import json

if not __debug__:
    raise SystemExit('Enable assertions.')

def bounds(x):
    assert 0 <= x < 9
    y = sum(x**j/factorial(j) for j in range(41))
    return y, y+x**41/factorial(41)/(1-x/42)

w = F(76,10000)
L = 100*w
budget = F(3312,1000)
points = [bounds((j+1)*w) for j in range(100)]
degrees = []
for i,(lo,hi) in enumerate(points):
    degree = 0
    for j,(a,b) in enumerate(points):
        assert hi+b<budget or lo+a>budget
        degree += int(i+j>=47 and hi+b<budget)
    degrees.append(degree)

E = sum(degrees)
S = sum(d*d for d in degrees)
assert (E,S)==(6290,422070)
T = w*w*E/2
V = w**3*S
energy = 1-L+L*L-(1+2*L)*T+T*T+V
assert energy==F('0.57810610800704')
first = (1-F('.41')+F('.41')**2)*(1-F('.35')+F('.35')**2)
assert first==F('0.58563225')

# Tail in units of the upper endpoint of block 2. The infinite tail
# at i=15 has relative cost sum (8+j)2^(-j) = 18.
r = (1,2,2,3,3,4,4,5,5,6,6,7,7)
width = (31,47,42,56,51,63,58,69,64,74,69,80,76)
offset = F(0)
D = F(0)
for ri,li in zip(r,width):
    D += ri/bounds(offset)[0]
    offset += F(li,100)
D += 18/bounds(offset)[0]
cap = F('5.768')
assert D<cap
old_head = bounds(L)[0]+bounds(F('.35'))[0]
assert old_head>budget
ratio = (cap+budget)/(cap+old_head)
bound = F('3.676565')*ratio*energy/first
assert bound<F('3.53384')
def ceil_scaled(x,den=10**12):
    return -(-x*den//1)
original = dict(degrees=degrees, sum_entries=E, sum_degree_squares=S,
    pair_mean=str(T), overlap=str(V), energy=str(energy), old_energy=str(first),
    scale=10**12, tail_upper=ceil_scaled(D), budget_ratio_upper=ceil_scaled(ratio),
    signed_upper=ceil_scaled(bound))

# Cap the largest degrees while respecting the very same squarefree model.
m = 150
mass = F(77,100)
w = mass/m
budget = F(3372,1000)
points = [bounds((j+1)*w) for j in range(m)]
A = [[0]*m for _ in range(m)]
for i,(lo,hi) in enumerate(points):
    for j,(a,b) in enumerate(points):
        assert hi+b<budget or lo+a>budget
        A[i][j] = int(hi+b<budget)
raw = list(map(sum,A))
need = [max(d-105,0) for d in raw]
assert sum(need)==3132 and sum(d>0 for d in need)==97
edges = 0
while max(need):
    order = sorted(range(m),key=lambda i:(-need[i],i))
    i = order[0]
    n = need[i]
    assert n < m
    for j in order[1:n+1]:
        assert A[i][j] == A[j][i] == 1 and need[j] > 0 and i != j
        A[i][j] = A[j][i] = 0
        need[j] -= 1
        need[i] -= 1
        edges += 1
assert edges==1566 and min(need)==0
degrees = list(map(sum,A))
assert degrees==[min(d,105) for d in raw]
E,S = sum(degrees),sum(d*d for d in degrees)
assert (E,S)==(14129,1383831)
T,V = w*w*E/2, w**3*S
new = 1-mass+mass**2-(1+2*mass)*T+T**2+V
cap = F("5.767433")
assert D < cap
assert bounds(mass)[1] < budget < old_head
ratio = (cap+budget)/(cap+old_head)
upper = F('3.676565')*ratio*new/first
assert upper < F('3.51902')
refined = dict(removed=edges, degrees=degrees,sum_entries=E,sum_degree_squares=S,
    energy=str(new),scale=10**12,budget_ratio_upper=ceil_scaled(ratio),
    signed_upper=ceil_scaled(upper))
print(json.dumps(dict(direct=original,capped=refined),indent=2))
