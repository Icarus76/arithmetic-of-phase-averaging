"""Run with Python 3.10+ using -I -B -S -X utf8. All calculations are local."""
import json, sys
if not __debug__:
    raise SystemExit("Assertions must be enabled.")
def emit(data):
    print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as Q
from math import factorial,prod,comb
from itertools import product
E=10**16
def lower(x):return Q((x*E).__floor__(),E)
def upper(x):return Q((x*E).__ceil__(),E)
def expint(x):
    assert x>=0 and x<=14
    t=Q(1);s=t
    for i in range(1,100):
        t=t*x/i
        s+=t
    return lower(s),upper(s+t*x/100/(1-x/101))
def Hbound(r,t1,t2):
    assert 0<t1<=t2<=Q(11,10) and r<=70
    def S(x):
        return sum(comb(k-1,r)**2 * x**k/factorial(k) for k in range(r+1,81))
    extra=(4*t2)**81/factorial(81)/(1-4*t2/82)
    return lower(1+S(t1)),upper(1+S(t2)+extra)
def gamma_inverse():
    # H_24 - 1/48 + 1/(12*24^2) - 1/(120*24^4) <= gamma+log 24 <= ...+1/(252*24^6)
    n=24
    x=sum(Q(1,j) for j in range(1,n+1))-Q(1,2*n)+Q(1,12*n*n)-Q(1,120*n**4)
    return lower(n/expint(x+Q(1,252*n**6))[1]),upper(n/expint(x)[0])
def bound(r,lam,r0,step):
    assert len(r)==len(lam)
    a,b=gamma_inverse()
    ell=Q(0);B1=B2=Q(0);C1=C2=Q(1)
    for k,t in zip(r,lam):
        t=Q(t,100)
        B1=lower(B1+k/expint(ell)[1]);B2=upper(B2+k/expint(ell)[0])
        u,v=Hbound(k,t,t)
        C1=lower(C1*u); C2=upper(C2*v)
        ell+=t
    B1=lower(B1+2*(r0+step)/expint(ell)[1])
    B2=upper(B2+2*(r0+step)/expint(ell)[0])
    log2lo=Q(6931471805599453,10**16)
    log2hi=log2lo+Q(1,10**16)
    log2sum=2*sum(Q(1,3)**(2*i+1)/(2*i+1) for i in range(24))
    assert log2lo<log2sum<log2sum+Q(9,4)*Q(1,3)**49/49<log2hi
    for k in range(r0,71,step):
        u,v=Hbound(k,log2lo,log2hi)
        C1=lower(C1*u);C2=upper(C2*v)
    # For all unprocessed factors r>70, a term j>=72 occurs at most j times.
    tail=72*(4*log2hi)**72/factorial(72)/(1-4*log2hi/72)
    C2=upper(C2/(1-tail))
    z1=lower(a*B1*C1); z2=upper(b*B2*C2)
    return dict(r=r,lambda_in_hundredths=lam,tail_r=r0,tail_step=step,
      budget_inverse_u0=[B1,B2],product=[C1,C2],limit_times_1e16=[int(E*z1),int(E*z2)])
signed=bound([1,1,1,2,2,3,3,4,4,5,5,6,6,7,7],[41,35,31,47,42,56,51,63,58,69,64,74,69,80,76],8,1)
positive=bound([2]*5+[4]*3+[6]*3+[8]*3+[10],[58,50,45,40,36,68,62,57,84,77,71,96,90,84,110],10,2)

assert signed['limit_times_1e16']==[36765641038001059,36765641038764936]
assert positive['limit_times_1e16']==[38962057458554861,38962057459364223]

def subsets(n):
    return [[i for i in range(n) if (s>>i)&1] for s in range(1<<n)]
def energy(c,r):
    return sum(a*b*prod((p for i,p in enumerate(r) if (u|v)>>i&1),start=Q(1)) for u,a in c.items() for v,b in c.items())
def unnorm(c,w):
    return sum(prod((w[i] for i in A),start=Q(1))*sum(t for k,t in c.items() if k&m==k)**2 for m,A in enumerate(subsets(len(w))))
def transfer():
    # Three target vertices, two bins, four origins with non-uniform masses.
    W=[Q(1,5),Q(1,7),Q(1,11),Q(1,13)]
    w=[Q(1,8),Q(1,9),Q(1,7)]
    bins=[[0,1],[0,1],[2,3]]
    assert sum(w[:2])<=sum(W[:2]) and w[2]<=sum(W[2:])
    c={0:1,1:-1,2:2,3:-3,4:-1,5:1,6:-2,8:1,10:-1,12:2}
    origin=unnorm(c,W)
    prob=Q(0);avg=Q(0)
    for pi in product(*bins):
        if len(set(pi))!=len(pi):continue
        mass=prod(W[x]/sum(W[y] for y in bins[i]) for i,x in enumerate(pi))
        pushed={j:c.get(sum(1<<pi[u] for u in A),0) for j,A in enumerate(subsets(3))}
        avg+=mass*unnorm(pushed,w)
        prob+=mass
    assert 0<prob<=1 and avg<=origin
    return dict(origin=origin,distinct=prob,weighted_target=avg)
def finite():
    # A finite weighted model with 4 labels. Lower exponents: 1/3,1/3,2/3,2/3.
    weights=[Q(1,4),Q(1,4),Q(1,5),Q(1,5)]
    exps=[1,1,2,2]
    allow=[m for m,A in enumerate(subsets(4)) if m and sum(exps[i] for i in A)<=3]
    p=[w/(1+w) for w in weights]
    best={}
    def denominator(r):return prod(1+x for x in r)
    terms={s:prod((weights[i] for i in A),start=Q(1)) for s,A in enumerate(subsets(4))}
    for signs in product((-1,0,1),repeat=len(allow)):
        c={0:1,**dict(zip(allow,signs))}
        F=[sum(x for u,x in c.items() if m&u==u) for m in range(16)]
        U=sum(v*v*terms[m] for m,v in enumerate(F))
        for key in (['signed','positive'] if min(F)>=0 else ['signed']):
            if key not in best or U<best[key]['minimum']:
                best[key]=dict(minimum=U,c=c,F=F)
    for v in best.values():
        c=v["c"]
        assert v["minimum"]==energy(c,p)*denominator(weights)
        # Poisson product moments use E Z^2=p+p^2 instead of p on an intersection.
        P=sum(x*y*prod((r*(1+r) if (u&m)>>i&1 else r for i,r in enumerate(p) if (u|m)>>i&1),start=Q(1))
             for u,x in c.items() for m,y in c.items())
        assert P<=energy(c,p)*(1+max(weights))**2
        v['poisson']=P
    return dict(weights=weights,exps=exps,budget=3,choices=3**len(allow),cases=best)
emit(dict(signed=signed,nonnegative=positive,finite=finite(),transfer=transfer()))
