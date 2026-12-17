"""Paper I. Exact integer and rational checks, no external files or packages.
Python 3.10+  -I -B -S -X utf8 check_endpoint.py
"""
from fractions import Fraction as F
from array import array
from functools import lru_cache
from itertools import product, combinations_with_replacement as multi
from math import gcd, lcm, prod, factorial, isqrt, comb
import json

if not __debug__:
    raise RuntimeError("Assertions are required.")

def divisors(n):
    low=[a for a in range(1,isqrt(n)+1) if n%a==0]
    return low+[n//a for a in reversed(low) if a*a<n]

@lru_cache(None)
def weight(n,d,p=0):
    div=[t for t in divisors(n) if not p or t<=p]
    return sum(gcd(*v) for v in product(div,repeat=d))

def phi(n):
    return sum(gcd(j,n)==1 for j in range(1,n+1))

def nearest(q,L):
    # Half-ties round downward.
    return (2*q+L-1)//(2*L)

def block_test(q,p,d):
    # lambda=1/(8p), computed entirely in unscaled integer coordinates.
    I=range(q,2*q)
    J={m for m in I if (2*q-m)*8*p<=q}
    V={l:0 for l in I if l not in J}
    cuts=0
    for m in J:
        for a in divisors(m):
            if a>p:continue
            i=m//a
            assert i not in V
            V[i]=m
            # Check every allowable row choice against all incidence columns.
            cut={l for l in I if l not in J and l%i==0}
            for n in I:
                assert int(n%i==0)-int(n in cut)==int(n==m)
            cuts+=1
    nn=hard=cheap=ties=0
    # Symmetry is used here only for entry costs, never for tensor rank.
    for inds in multi(sorted(V),d):
        L=lcm(*inds)
        a=(2*q)%(2*L)
        gap=abs(a-L)
        n=nearest(q,L)
        assert min((q-L*(n+t))**2 for t in (-1,1))-(q-L*n)**2==gap*L
        label=V[inds[0]]
        if label and all(V[x]==label for x in inds):
            cheap+=1
            if label%2:
                g=gcd(*(label//x for x in inds))
                assert gap*label==L*g*(2*q-label)
                assert (q-L*(n-1))**2-(q-L*n)**2==gap*L
        else:
            hard+=1
            assert 16*p*gap>=L
        ties+=int(gap==0)
        nn+=1
    assert hard+cheap==nn==comb(len(V)+d-1,d)
    for m in J:
        group=[v for v,w in V.items() if w==m]
        expense=F(0)
        for inds in product(group,repeat=d):
            v=lcm(*inds)
            expense+=F(abs((2*q)%(2*v)-v),v)
        if m%2:assert expense==F((2*q-m)*weight(m,d,p),m)
        else:assert expense>=F(7,8)
    return dict(Q=q,P=p,d=d,groups=len(J),row_choices=cuts,
                multisets=nn,outside=hard,inside=cheap,ties_on_V=ties)

def boundary_blocks():
    # Lemma 5.1, lambda=1/16 and P=2, at every integer Q in [2,60].
    rows=[block_test(q,2,3) for q in range(2,61)]
    assert len(rows)==59
    assert all(row['ties_on_V']==0 for row in rows)
    return dict(orders=len(rows),multisets=sum(r['multisets'] for r in rows),
                row_choices=sum(r['row_choices'] for r in rows))

def avg_test(p,d):
    # Direct periodic average, versus a finite sum over the truncated valuations.
    L=lcm(*range(1,p+1))
    avg=sum(F(1,weight(j,d,p)) for j in range(1,L+1,2))/L
    law=F(0)
    for g in divisors(L):
        if g%2:law+=F(phi(L//g),L*weight(g,d,p))
    assert law==avg
    return dict(P=p,period=L,d=d,average=str(avg))

def construction(q,H,B,y,d):
    assert H>2*B and 2*y*B<1
    primelike=lcm(*range(1,H+1))
    J0=(2*q)//H
    used=set()
    selected={}
    counted=F(0)
    cost=F(0)
    for b in range(1,B+1,2):
        f=weight(b,d)
        selected[b]=0
        for m in range(b*((q+b-1)//b),2*q,b):
            if gcd(m//b,primelike)!=1 or F(f*(2*q-m),m)>y:continue
            sel={m//a for a in divisors(b)}
            assert sel=={i for i in divisors(m) if i>J0}
            assert not used.intersection(sel)
            used.update(sel)
            partial=F(0)
            for inds in product(sorted(sel),repeat=d):
                v=lcm(*inds)
                n=nearest(q,v)
                partial+=F((q-(n-1)*v)**2-(q-n*v)**2,v*v)
            assert partial==F(f*(2*q-m),m)
            cost+=partial
            counted+=F(f*(2*q-m),m)
            selected[b]+=1
    assert cost==counted>0 and all(selected.values())
    return dict(Q=q,H=H,B=B,y=str(y),d=d,J0=J0,
                counts_by_odd_part=selected,unique_axis_labels=len(used),
                cost_times_1e12=[(cost*10**12).__floor__(),(cost*10**12).__ceil__()])

def logs(n=28):
    # 2 * atanh(1/3) = log 2. Geometric domination of the tail.
    z=F(1,3)
    a=2*sum(z**(2*k+1)/(2*k+1) for k in range(n))
    return a,a+2*z**(2*n+1)/((2*n+1)*(1-z*z))

def exp_enclosure(x,n=22):
    assert 0<x<1
    a=sum(x**k/factorial(k) for k in range(n))
    return a,a+x**n/factorial(n)/(1-x/(n+1))

def root_interval(a,b,places=8):
    t=10**places
    lo=isqrt(int(a*t*t))
    hi=isqrt(int(b*t*t))+1
    assert F(lo*lo,t*t)<=a<=b<F(hi*hi,t*t)
    return [lo,hi]

def constant(N=2_000_000,d=3):
    # Every integer division rounds down. The omitted series is at most 1/N.
    scale=10**22
    sp=array('I',[0])*(N+1)
    for p in range(3,isqrt(N)+1,2):
        if not sp[p]:
            for i in range(p*p,N+1,2*p):
                if not sp[i]:sp[i]=p
    total=0
    for b in range(1,N+1,2):
        Fd=1
        r=b
        while r>1:
            p=sp[r] or r
            j=0
            f=1
            while r%p==0:
                r//=p
                j+=1
                f=p*f+(j+1)**d-j**d
            Fd*=f
        if b<250:
            assert Fd==weight(b,d)==sum(phi(g)*len(divisors(b//g))**d for g in divisors(b))
        assert Fd>=b
        total+=scale//(b*Fd)
    lo=F(total,scale)
    hi=F(total+(N+1)//2,scale)+F(1,N)
    # Gamma bounded from both sides by telescoping the harmonic remainder.
    u,v=logs()
    n=4096
    harmonic=sum(scale//j for j in range(1,n+1))
    gl=F(harmonic,scale)-12*v-F(1,2*n)
    gh=F(harmonic+n,scale)-12*u-F(1,2*(n+1))
    l=F((gl*scale).__floor__(),scale)
    h=F((gh*scale).__ceil__(),scale)
    el=exp_enclosure(l)[0]
    eh=exp_enclosure(h)[1]
    c=root_interval(8*lo/eh,8*hi/el)
    return dict(d=d,odd_series_cutoff=N,scale_for_floor_sums=scale,
        A_times_1e8=[(lo*10**8).__floor__(),(hi*10**8).__ceil__()],
        gamma_times_1e8=[(gl*10**8).__floor__(),(gh*10**8).__ceil__()],c_times_1e8=c)

if __name__=="__main__":
    print(json.dumps(dict(
        exact_blocks=[block_test(*v) for v in [(37,2,3),(73,3,3),(121,5,3),(133,4,3),(55,2,4)]],
        averages=[avg_test(p,3) for p in (2,3,5,7,9)],
        deletion_checks=[construction(50021,19,7,F(1,18),3),construction(50111,11,5,F(1,12),4)],
        endpoint=constant(), supplement=boundary_blocks()),indent=2))
