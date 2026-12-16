"""Independent rational checks for Paper I. Python 3.10+; no external packages."""
from fractions import Fraction as F
from math import gcd, lcm, prod, isqrt, factorial
from itertools import product, combinations_with_replacement
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

D = 10**30
def down(x): return (x*D).__floor__()
def up(x): return (x*D).__ceil__()
def ceildiv(x,y): return (x+y-1)//y

def ataninverse(q,n):
    s = sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(n))
    t = s + F((-1)**n, (2*n+1)*q**(2*n+1))
    return min(s,t),max(s,t)

def gamma_interval():
    n=2**21
    hh=sum(D//i for i in range(1,n+1))
    z=F(1,3)
    l2=2*sum(z**(2*k+1)/(2*k+1) for k in range(40))
    u2=l2+2*z**81/(81*(1-z*z))
    lo=F(hh,D)-21*u2-F(1,2*n)
    hi=F(hh+n,D)-21*l2-F(1,2*(n+1))
    return F(down(lo),D),F(up(hi),D)

def exponential(x):
    assert 0<x<1
    s=sum(x**j/factorial(j) for j in range(32))
    return s,s+x**32/factorial(32)/(1-x/33)

def decimalbox(x,y,n=12):
    scale=10**n
    return [int((x*scale).__floor__()),int((y*scale).__ceil__())]

def constant_euler(R=2_000_000):
    # Composite marking, accelerated by factoring the odd part of zeta(2).
    seen=bytearray(R+1)
    for p in range(3,isqrt(R)+1,2):
        if not seen[p]:
            start=p*p
            seen[start::2*p]=b"\x01"*(((R-start)//(2*p))+1)
    lo=hi=D
    nprime=0
    for p in range(3,R+1,2):
        if seen[p]: continue
        nprime+=1
        j=0; power=1; f=1; slo=shi=D
        while (power*p)**2<D:
            j+=1
            power*=p
            f=p*f+(j+1)**3-j**3
            slo+=D//(power*f)
            shi+=ceildiv(D,power*f)
        # after multiplying by 1-p^(-2), missing terms are <= p^(-2j-2)
        dd=p*p
        a=slo*(dd-1)//dd
        b=ceildiv(shi*(dd-1),dd)+1
        assert 0<a<=b and a<=D
        lo=lo*a//D
        hi=ceildiv(hi*b,D)
    tail=F(7,2*R**2)+F(1,3*R**3)
    al,au=ataninverse(5,28)
    bl,bu=ataninverse(239,10)
    pl,pu=16*al-4*bu,16*au-4*bl
    x=F(lo,D)*(1-tail)*pl**2/8
    y=F(hi,D)*pu**2/8
    gl,gu=gamma_interval()
    a=8*x/exponential(gu)[1]
    b=8*y/exponential(gl)[0]
    u=10**12
    ll=isqrt(int(a*u*u)); hh=isqrt(int(b*u*u))+1
    assert F(ll*ll,u*u)<=a<=b<F(hh*hh,u*u)
    assert 221120297*10**4 < ll < hh < 221120352*10**4
    return dict(odd_primes=nprime, cutoff=R, scale=10**12,
                gamma=decimalbox(gl,gu), A3=decimalbox(x,y), c3=[ll,hh])

def capacities():
    cases=paths=0
    for A,B,C in product(range(1,15),repeat=3):
        a,b,c=sorted((A,B,C))
        n=a*b-(max(0,a+b-c)**2//4)
        assert min((A-j)*(B-j)+j*C for j in range(min(A,B)+1))==n
        T=(A+B+C-3)//2
        cut=[(x,y,T-x-y) for x in range(A) for y in range(B) if 0<=T-x-y<C]
        assert len(cut)==n
        L={(x,z):i for i,(x,y,z) in enumerate(cut)}
        M={(x,y):i for i,(x,y,z) in enumerate(cut)}
        R={(y,z):i for i,(x,y,z) in enumerate(cut)}
        found=[]
        for x,y,z in product(range(A),range(B),range(C)):
            if (x,z) in L and (x,y) in M and (y,z) in R:
                paths+=1
                s=(x+z-T)**2+y*y+2*y*(x-T)+2*y*z
                assert s==(x+y+z-T)**2
                if s==0:
                    assert L[x,z]==M[x,y]==R[y,z]
                    found.append(L[x,z])
        assert sorted(found)==list(range(n))
        cases+=1
    return dict(triples=cases,active_paths=paths)

def nearest(x): return (2*x.numerator+x.denominator-1)//(2*x.denominator)
def excess(x,k): return (x-k)**2-(x-nearest(x))**2
def greedy_mass():
    # A single axis of the local-map proof. Enumerate all 2 by 3 maps
    # over {-1,0,1}, including maps supported only on unused coordinates.
    vectors=list(product((-1,0,1),repeat=2))
    def det(x,y):return x[0]*y[1]-x[1]*y[0]
    total=zero=nonzero_map=0
    for p in ((3,0,0),(2,1,0),(1,1,0),(2,1,1),(1,1,1)):
        for v in product(vectors,repeat=3):
            total+=1
            keep=[]
            for i,u in enumerate(v):
                if any(u) and (not keep or (len(keep)==1 and det(v[keep[0]],u))):
                    keep.append(i)
            t=sum(p[i] for i in keep)
            if t==0:
                zero+=1
                assert all(not any(v[i]) for i,x in enumerate(p) if x)
                nonzero_map+=int(bool(keep))
                continue
            assert 0<t<=sum(p)
            q={i:F(p[i],t) for i in keep}
            assert sum(q.values())==1
            for i,u in enumerate(v):
                if not any(u):continue
                if len(keep)==1:
                    a=keep[0]
                    assert det(v[a],u)==0
                    used=[a]
                else:
                    a,b=keep
                    used=[j for j,c in [(a,det(u,v[b])),(b,det(v[a],u))] if c]
                assert used and all(j<=i and q[j]>=F(p[i],sum(p)) for j in used)
    assert 0<nonzero_map<zero<total
    return dict(maps_and_weights=total,zero_mass=zero,zero_mass_nonzero_map=nonzero_map)

def sign_tests():
    checked=0
    for a,b,k in product(range(-32,33),range(-4,5),range(-4,5)):
        x=F(a,8); h=F(abs(b),32); y=x+F(b,32)
        v=abs(excess(x,k)-excess(y,k))
        assert v<=2*h*(abs(k-nearest(x))+1)
        assert v<=2*h*(abs(k-nearest(y))+1)
        checked+=1
    return checked

def small_and_band():
    u=[2,1,1]
    B=[[6//lcm(i,j,k) for j,k in product(range(1,4),repeat=2)] for i in range(1,4)]
    G=[[sum(x*y for x,y in zip(a,b)) for b in B] for a in B]
    total=sum(G[i][i] for i in range(3))
    proj=F(sum(u[i]*u[j]*G[i][j] for i,j in product(range(3),repeat=2)),sum(t*t for t in u))
    grid=sum((F(t,6)-F(nearest(F(t,3)),2))**2 for row in B for t in row)
    assert (total,proj,grid)==(139,128,F(19,36))
    bands=near=far=checks=0
    for Q in [2,3,5,9,12,20,31]:
        t=F(1,8)
        h=t/4
        for inds in combinations_with_replacement(range(1,2*Q+2),3):
            L=lcm(*inds)
            x=F(Q,L)
            m=nearest(x)
            assert m==sum(int(n%L==0) for n in range(Q,2*Q))
            bands+=1
            g=1-2*abs(x-m)
            if g<=t: near+=1
            else: far+=1
            for y in (x-h,x+h):
                if g>t: assert nearest(y)==m
                for k in range(m-1,m+2):
                    a,b=excess(x,k),excess(y,k)
                    assert abs(a-b)<=2*h*(abs(k-m)+1)
                    assert abs(a-b)<=2*h*(abs(k-nearest(y))+1)
                    if g>t:
                        assert a>=t*abs(k-m) and b>=t/2*abs(k-m)
                        assert abs(a-b)==2*h*abs(k-m)
                    checks+=1
    return dict(gram=G, error_grid=str(grid), error_one_slice=str((total-proj)/36),
                triples=bands, near=near,far=far,local_excess_tests=checks)

if __name__=='__main__':
    print(json.dumps(dict(euler=constant_euler(), capacity=capacities(),
                          grid=small_and_band(),
                          supplement=dict(greedy=greedy_mass(),signed_excess=sign_tests())),indent=2))
