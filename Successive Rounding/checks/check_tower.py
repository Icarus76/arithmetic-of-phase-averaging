"""Integer certificates for The cost of successive rounding. Requires Python 3.10+."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
def emit(data): print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from math import comb, gcd, prod, lcm
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
@lru_cache(None)
def ds(n):
    return [i for i in range(1,n+1) if n%i==0]
@lru_cache(None)
def phi(n):
    return sum(gcd(n,i)==1 for i in range(n))
def weights(n,s=1):
    return {d:Q(prod(1-Q(1,p**s) for p in ds(n//d) if len(ds(p))==2),d**s) for d in ds(n)}
def rnd(x):
    return (2*x.numerator+x.denominator-1)//(2*x.denominator) # half downward
def Phi(t):
    j=rnd(t)
    return 2*j*t-j*j

@lru_cache(None)
def transition(M,N,s):
    assert M%N==0
    w=weights(M,s)
    v=weights(N,s)
    T={y:{x:w[x]/v[y] for x in w if gcd(x,N)==y} for y in v}
    assert all(sum(row.values())==1 for row in T.values())
    if s==1:
        assert all(w[d]==Q(phi(M//d),M) for d in w)
    return T

def evaluate(chain,x,s=1,ties=False,grids=None):
    w=weights(chain[0],s)
    z=x.copy()
    passes=[]
    avg=lambda z,row:sum(z[d]*p for d,p in row.items())
    for i,(M,N) in enumerate(zip(chain,chain[1:])):
        q=grids[i] if grids else 1
        u={d:avg(z,row) for d,row in transition(M,N,s).items()}
        if not ties and any((v*q).denominator==2 for v in u.values()):return None
        z={d:Q(rnd(v*q),q) for d,v in u.items()}
        passes.append(dict(scale=N,mean=u,chosen=z))
    u={d:avg(x,row) for d,row in transition(chain[0],chain[-1],s).items()}
    m={d:rnd(v) for d,v in u.items()}
    loss=lambda a:sum(p*(x[d]-a[gcd(d,chain[-1])])**2 for d,p in w.items())
    seq=loss(z)
    opt=loss(m)
    h=len(chain)-1
    delta=seq-opt
    dmax=sum(Q(1,2*q) for q in grids) if grids else Q(h,2)
    assert 0<=delta<=Phi(dmax)
    assert delta==sum(p*Phi(abs(z[d]-u[d])) for d,p in weights(chain[-1],s).items())
    if grids is None:
        assert seq<=(2**h-1)*opt
        for y,row in transition(chain[0],chain[-1],s).items():
            assert sum(p*x[d]**2 for d,p in row.items())>=V(h,abs(int(z[y])))
    return dict(chain=chain,s=s,X=x,steps=passes,direct_mean=u,direct=m,risk_direct=opt,
                risk_sequential=seq,extra=delta)

def extremizer(chain,s=1,ties=False):
    L=chain[-1]
    z={d:0 for d in ds(L)}
    bound={d:Q(0) for d in ds(L)}
    for M,N in reversed(list(zip(chain,chain[1:]))):
        a={}
        for parent,row in transition(M,N,s).items():
            D=lcm(*(v.denominator for v in row.values()))
            top=next(d for d in row if row[d]==Q(1,D))
            inc=D//2 if ties else (D-1)//2
            for d in row:a[d]=z[parent]+inc*(d==top)
            y=gcd(parent,L)
            bound[y]+=transition(N,L,s)[y][parent]*Q(inc,D)
        z=a
    val=sum(weights(L,s)[y]*Phi(b) for y,b in bound.items())
    rec=evaluate(chain,z,s,ties)
    assert rec['extra']==val and all(abs(rec['direct_mean'][y])==b for y,b in bound.items())
    return val

@lru_cache(None)
def V(h,k):
    return Q(sum(comb(h,j)*(k-j)**2 for j in range(min(h,k)+1)),2**h)
def chains(n):
    yield [n]
    for d in ds(n)[:-1]:
        for rest in chains(d):yield [n]+rest

case15=evaluate([15,3,1],{1:0,3:1,5:2,15:3})
assert case15["extra"]==Q(7,15)==extremizer([15,3,1])
tie4=evaluate([4,2,1],{1:0,2:1,4:2},ties=True)
assert tie4["extra"]==Q(1,2)==extremizer([4,2,1],ties=True)
assert extremizer([4,2,1])==0
info=dict(example15=case15,tie4=tie4)
counts={}
for s in (1,2):
    n=zero=tied=0
    for M in range(2,65):
        for c in chains(M):
            if len(c)<2:continue
            n+=1
            val=extremizer(c,s)
            tv=extremizer(c,s,True)
            assert val<=tv
            if val==0:zero+=1
            if tv>val:tied+=1
            if sum(len(ds(p))==2 for p in ds(M//c[-1]))==1:assert val==0
    counts[s]=dict(chains=n,universal_optimal=zero,ties_possible_increase=tied)
info['all_strict_chains_M_le_64']=counts
brute=[]
for c,B in (([15,3,1],3),([12,6,2,1],1),([27,9,3,1],2),([30,15,3,1],1)):
    count=0
    best=Q(0)
    best_any=Q(0)
    domain=range(-B,B+1)
    for x in product(domain,repeat=len(ds(c[0]))):
        f=dict(zip(ds(c[0]),x))
        item=evaluate(c,f,ties=True)
        best_any=max(item["extra"],best_any)
        item=evaluate(c,f)
        if item is None:continue
        count+=1
        best=max(best,item["extra"])
    e,et=extremizer(c),extremizer(c,ties=True)
    assert best<=e and best_any<=et
    brute.append(dict(chain=c,height=B,all_profiles=len(domain)**len(ds(c[0])),
                      unique=count,observed=best,sharp=e,with_ties=best_any,sharp_ties=et))
info['bounded_enumeration']=brute
# Grid allocations, all weak compositions of the bit budget.
def compositions(n,b):
    if n==1:
        yield [b]
    else:
        for i in range(b+1):
            for t in compositions(n-1,b-i):yield [i]+t
alloc=0
for n in range(1,7):
    for b in range(13):
        r=b%n
        pred=Q(2*n-r,2**(1+b//n))
        best=min(sum(Q(1,2**a) for a in vec) for vec in compositions(n,b))
        assert best==pred
        alloc+=1
info["bit_budgets_checked"]=alloc
info["grid_example"]=evaluate([105,35,7,1],{d:int(d%3==0)+int(d%5==0)+3*int(d%7==0) for d in ds(105)},grids=[1,2,1])
ps=[5,7,11,13]
A=sum((Q(p-1,2*p) for p in ps),Q(0))
info['four_prime_example']=dict(primes=ps,direct_mean=A,direct=rnd(A),seq=0,extra=Phi(A))
assert rnd(A)==2
# Coefficient polynomials are keyed by a bit mask over the independent blocks.
def advance(t,H,F):
    R=[{}]
    for k in range(1,H+1):
        base=F[k-1].copy()
        diff={d:F[k].get(d,0)-F[k-1].get(d,0) for d in F[k].keys()|F[k-1].keys()}
        sign=1<<((t-1)*H+k-1)
        for d,v in diff.items():
            if v:base[d|sign]=v
        R.append({d:v for d,v in base.items() if v})
    used=set()
    for k,w in enumerate(R):
        assert w.get(0,0)==max(k-t,0)
        assert all(abs(v)<=1 for d,v in w.items() if d)
        assert not used.intersection(w)
        used.update(d for d in w if d)
    return R
def adaptive(h,H):
    F=[{0:j} if j else {} for j in range(H+1)]
    for t in range(1,h+1):F=advance(t,H,F)
    return F[-1]
profiles=[]
for h in range(1,13):
    for H in range(1,h+1):
        poly=adaptive(h,H)
        assert all(abs(v)==1 and d for d,v in poly.items())
        assert sum(poly.values())==H
        if H==max(1,h//3):
            profiles.append([h,H,len(poly),V(h,H)])
info['adaptive_polynomials_h_H_support_V']=profiles
# Full independent-atom enumeration of a height-one decision tree: h=4, H=2.
# Rational probabilities below are abstract block masses, not actual prime samples.
h,H=4,2
poly=adaptive(h,H)
q=[Q(51+i,101+2*i) for i in range(h*H)]
cur={}
for msk in range(1<<(h*H)):
    val=sum(v for d,v in poly.items() if d&msk==d)
    k=H
    for t in range(h,0,-1):
        if k and not msk&(1<<((t-1)*H+k-1)):k-=1
    assert val==k
    cur[msk]=val
mean=sum(v*prod(p if m>>i&1 else 1-p for i,p in enumerate(q)) for m,v in cur.items())
energy=sum(v*v*prod(p if m>>i&1 else 1-p for i,p in enumerate(q)) for m,v in cur.items())
for i in range(h):
    nxt={}
    for m in range(0,1<<(h*H),1<<((i+1)*H)):
        val=sum(cur[m+(j<<(i*H))]*prod(q[i*H+k] if j>>k&1 else 1-q[i*H+k] for k in range(H)) for j in range(1<<H))
        assert val.denominator%2!=0
        nxt[m]=rnd(val)
    cur=nxt
assert cur[0]==H and energy>=V(h,H)
info['abstract_independent_atoms']=dict(h=h,H=H,p=q,poly=poly,atoms=1<<(h*H),seq=cur[0],mu=mean,energy=energy,bound=V(h,H))
# Powers of two as exact recurrence check, and a rational approach to both extremal constants.
rows=[]
for h in (1,2,3,4,8,16,32,64,128):
    for k in range(h+2):
        assert (V(h,k)==(V(h-1,k)+V(h-1,max(0,k-1)))/2)
    u=Q(500001,1000001)**h
    rows.append(dict(h=h,absolute=Phi(Q(h,2)),risk_factor=2**h-1,
                 binary_example_ratio=(1/u-1 if h>=2 else Q(1)),
                 V_quarter=V(h,h//4)))
info['growth']=rows
emit(info)
