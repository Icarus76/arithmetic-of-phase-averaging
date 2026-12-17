"""Integer certificates for The cost of successive rounding. Requires Python 3.10+."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
def emit(data): print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as Q
from math import comb
from hashlib import sha256


# All totals have denominator 2**h. At index k, F is the count below k and
# p is the multiplicity of k. Summing (h-2j)b_j=(j+1)b_{j+1}-jb_j
# separately against 1 and j eliminates the two truncated moments.
def atom(h,A,k,F,p):
    T=(h*F-k*p)//2
    S=((h+1)*T-(k-1)*k*p)//2
    m=k*F-T
    e=k*k*F-2*k*T+S
    j=(m+A//2)>>h
    phi=j*((m<<1)-j*A)
    return e,e-phi,k*(k*A-2*m)+phi,m

def enumerate_from_zero(h,A):
    F=0
    p=1
    for k in range(h+1):
        yield atom(h,A,k,F,p)
        F+=p
        p=p*(h-k)//(k+1)
    assert F==A and p==0

def unit_best(atoms,mode,A):
    best=Q(-1)
    for i,p in enumerate(atoms):
        b,w=p[mode],p[2]
        if b>A:continue
        best=max(best,Q(w,A))
        for j in range(i+1,len(atoms)):
            y,z=atoms[j][mode],atoms[j][2]
            if y<=A:continue
            best=max(best,Q((y-A)*w+(A-b)*z,A*(y-b)))
    return best

def place_at_one(h,A):
    k=h//2
    p=comb(h,k)
    F=(A-p)//2 if h%2==0 else A//2-p
    hi=atom(h,A,k,F,p)
    assert hi[0]>=A
    while hi[0]>=A:
        p=p*k//(h-k+1)
        F-=p
        k-=1
        lo=atom(h,A,k,F,p)
        if lo[0]<A:
            return k,lo,hi
        hi=lo
    raise ValueError(h)

unequal=[]
small={}
for h in range(2,52):
    A=1<<h
    atoms=list(enumerate_from_zero(h,A))
    for k,(e,r,w,m) in enumerate(atoms):
        assert e==sum((k-j)**2*comb(h,j) for j in range(k))
        assert m==sum((k-j)*comb(h,j) for j in range(k))
        assert r==min(e-2*z*m+z*z*A for z in range(k+1))
        assert w==sum(min(k,j)**2*comb(h,j) for j in range(h+1))-r
    energy=unit_best(atoms,0,A)
    risk=unit_best(atoms,1,A)
    assert risk>=energy
    if risk>energy:unequal.append(h)
    if h in [6,25,51]:small[h]=[str(risk),str(energy)]
assert unequal==list(range(2,25))+[26,28,29,30,31,33,35,40,42,51]
assert small[6]==['311/40','1771/272']

hashes=sha256()
count=0
contacts=0
strict=0
extras=[]
end=4095
for h in range(52,end+1):
    A=1<<h
    d,lo,hi=place_at_one(h,A)
    assert lo[0]==lo[1]<A<=hi[0]==hi[1] and 2*hi[3]<=A,(d,h)
    dy=hi[2]-lo[2]
    dx=hi[0]-lo[0]
    assert dy>0 and dx>0
    u=lo[2]*dx-dy*lo[0]
    oldr=olde=oldw=-1
    for k,(e,r,w,m) in enumerate(enumerate_from_zero(h,A)):
        assert 0<=r<=e and (oldr<r and olde<e and oldw<w),(h,k)
        oldr,olde,oldw=r,e,w
        # A single upper supporting line at the budget straddling pair for
        # BOTH data sets: r<=e and dy>0.
        slack=u+dy*r-dx*w
        assert slack>=0,(h,k,d)
        if slack==0:
            contacts+=1
            if k not in (d,d+1):extras.append((h,k))
        else:strict+=1
        if k==d or k==d+1:assert slack==0
        count+=1
    for val in (h,d,u,dx,dy):
        hashes.update(format(val,'x').encode()+b'\n')

assert count==(end+1)*(end+2)//2-52*53//2
report=dict(checked=[2,end],all_pairs_through=51,h_with_difference=unequal,samples=small,dual_lines=end-51,
            points=count,contacts=contacts,strict=strict,other_contacts=extras,sha256_lines=hashes.hexdigest())
if end==4095:
    assert not extras and contacts==8088 and strict==8381190
    emit(report)
