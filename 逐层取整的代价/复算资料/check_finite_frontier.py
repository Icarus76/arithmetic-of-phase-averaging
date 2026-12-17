"""Integer certificates for The cost of successive rounding. Requires Python 3.10+."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
def emit(data): print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as F
from math import comb
from itertools import product

def phi(t):
    k=(2*t+1)//2
    return 2*k*t-k*k

def hull(points):
    # Each tuple is (budget, excess loss, cap).  Sorting and cross-products are exact.
    H=[]
    for e,w,d in points:
        if H: assert H[-1][0]<e and H[-1][1]<=w
        while len(H)>=2:
            a,b=H[-2][:2];c,f=H[-1][:2]
            if (f-b)*(e-c)>(w-f)*(c-a): break
            H.pop()
        H.append((e,w,d))
    return H

def value(H,b):
    assert b>=0
    for (e,w,d),(f,v,k) in zip(H,H[1:]):
        if b<=f: return w+(v-w)*(b-e)/(f-e)
    return H[-1][1]

def nearest(t):
    return (2*t+1)//2

def make(h):
    scale=2**h
    mu=nu=0
    tail=scale
    A=[]
    for d in range(h+1):
        x,y=F(mu,scale),F(nu,scale)
        w=phi(x)
        row=(x,y,y-w,y+d*d-2*d*x,w)
        A.append(row)
        assert row[3]>=row[2]>=0 and row[3]<=y
        if d:
            assert 0<x-A[-2][0]<1 and y-A[-2][1]==(2*d-1)*(x-A[-2][0])
            assert d-nearest(x)-(d-1-nearest(A[-2][0])) in (0,1)
        tail-=comb(h,d)
        mu+=tail;nu+=(2*d+1)*tail
    return A

def inspect(h,saveall):
    A=make(h)
    if h<=32:
        for d,(x,y,r,e,w) in enumerate(A):
            B=[F(comb(h,j),2**h) for j in range(h+1)]
            assert sum(p*min(j,d) for j,p in enumerate(B))==x
            assert sum(p*min(j,d)**2 for j,p in enumerate(B))==y
            assert sum(p*max(d-j,0)**2 for j,p in enumerate(B))==e
            assert min(y-2*t*x+t*t for t in range(h+1))==r
            # Small cases of the lower supporting lines are independently tested below via DP.
    sets=[]
    for idx in (2,3):
        P=[(row[idx],row[4],d) for d,row in enumerate(A)]
        H=hull(P)
        assert H[-1][0]==(F(h+(h%2),4) if idx==2 else F(h*(h+1),4))
        assert H[-1][1]==h*h//4
        assert H[1][1]/H[1][0]==2**h-2
        assert all(value(H,e)>=w for e,w,d in P)
        if h<=20:
            for b in [F(1),F(1,2**h),F(1,10),F(h,7),F(5,3)]:
                # Check by trying every two-point mixture using all original points.
                direct=max([w for e,w,d in P if e<=b]+
                    [w+(v-w)*(b-e)/(f-e) for e,w,d in P for f,v,k in P if e<=b<=f and e<f])
                assert direct==value(H,b)
        sets.append(dict(vertices=[d for e,w,d in H],unit=value(H,F(1)),saturation=H[-1][0]))
    if saveall: return dict(h=h,columns=["mu","nu","Rstar","positive_energy","Delta"],caps=A,risk=sets[0],positive=sets[1])
    return dict(h=h,risk=sets[0],positive=sets[1])

def backward(h):
    # Independent minimization: at each integer consider every two-point law on a finite interval.
    calls=0
    for d in range(h):
        w={x:F((x-d)*(x-d-1)) for x in range(-h,h+1)}
        for i in range(h):
            old=w
            w={}
            for x in range(-h+i+1,h-i):
                options=[old[x]]
                for a in old:
                    for b in old:
                        if a>=b:continue
                        for sign in [-1,1]:
                            num=2*(x-a)+sign
                            if 0<=num<=2*(b-a):
                                options.append(old[a]+F(num,2*(b-a))*(old[b]-old[a]))
                w[x]=min(options);calls+=1
        exact=sum(F(comb(h,i)*(min(i,d)-d)*(min(i,d)-d-1),2**h) for i in range(h+1))
        assert w[0]==exact
    return calls

def mobius(a,n):
    b=list(a)
    for i in range(n):
        for s in range(1<<n):
            if s>>i&1:b[s]-=b[s^(1<<i)]
    return b

def hits(s,t):
    # One bit pair per position. Red if the first bit is set, blue if only the second is set.
    b=0
    for j in range(t):
        u=s>>(2*j)&3
        if (u&1 and b%2==0) or (u==2 and b%2):b+=1
    return b

def height(h):
    # Evaluate the complete Boolean tables for the retained and active words, then invert.
    p,q=F(4,9),F(7,9)
    rho=[(1-p)*(1-q),p*(1-q),(1-p)*q,p*q]
    assert 0<p<F(1,2) and 0<(1-p)*q<F(1,2)
    pi=[F(1)]
    for _ in range(h):pi=[a*b for b in rho for a in pi]
    C=[hits(s,h) for s in range(4**h)]
    G=[sum(a*max(k-v,0) for a,v in zip(pi,C)) for k in range(h+1)]
    M=[nearest(x) for x in G]
    assert all(abs(x-m)<F(1,2) for x,m in zip(G,M))
    assert all(b-a in (0,1) for a,b in zip(M,M[1:]))
    checks=0
    for d in range(1,h+1):
        K=[min(hits(s,d),d) for s in range(4**d)]
        assert max(map(abs,mobius([M[k] for k in K],2*d)))<=1
        for signed in [False,True]:
            for t in range(h+1):
                vals=[max(k-hits(s,t),0)-signed*M[k] for k in K for s in range(4**t)]
                assert max(map(abs,mobius(vals,2*(t+d))))<=1
                if t:
                    for k,s in product(range(d+1),range(4**(t-1))):
                        z=max(k-hits(s,t-1),0)
                        mean=sum(rho[u]*max(k-hits(s+u*4**(t-1),t),0) for u in range(4))
                        assert abs(mean-z)<F(1,2)
                checks+=len(vals)
    return checks

def main():
    rows=[inspect(h,h<=12) for h in [*range(2,81),128,256,512]]
    six=rows[4]
    assert six["risk"]["unit"]==F(311,40)

    dp=sum(backward(h) for h in range(1,9))
    mx=sum(height(h) for h in range(1,5))
    result=dict(description="Exact polygon, binary-word checks on finite blocks and DP on finite integer intervals",
                convention="h>=2. Cap d equals its row index from zero. Odd binomial ties use a nearest integer.",
                bellman_nodes=dp,boolean_values=mx,rows=rows)
    emit(result)

if __name__=="__main__": main()
