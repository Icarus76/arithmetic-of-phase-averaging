"""Integer certificates for The cost of successive rounding. Requires Python 3.10+."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
def emit(data): print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as F
from math import comb, gcd
from bisect import bisect_left
from itertools import product

def phi(t):
    k=(2*t+1)//2
    return 2*k*t-k*k

def rows(h):
    P=[F(comb(h,j),2**h) for j in range(h+1)]
    out=[]
    for d in range(h+1):
        u=sum(min(d,j)*p for j,p in enumerate(P))
        v=sum(min(d,j)**2*p for j,p in enumerate(P))
        w=phi(u);e=sum(max(d-j,0)**2*p for j,p in enumerate(P))
        out.append((u,v,v-w,e,w))
    return out

def segments(A):
    for (a,v,*_), (b,u,*_) in zip(A,A[1:]):
        k=(2*a+1)//2
        t=F(2*k+1,2)
        if a<t<b:
            s=v+(u-v)*(t-a)/(b-a)
            yield a,v,t,s
            yield t,s,b,u
        else:yield a,v,b,u

def direct(A,B):
    if not B:return F(0)
    # Largest affine objective on the closure of each strictly feasible segment.
    best=F(0)
    for a,v,b,u in segments(A):
        x=v-phi(a);y=u-phi(b)
        if min(x,y)>=B:continue
        if y<=B:best=max(best,phi(b))
        else:best=max(best,phi(a)+(B-x)*(phi(b)-phi(a))/(y-x))
    return best

def first_crossing(A,B):
    if B<=A[1][2]:return F(0)
    d=bisect_left([r[2] for r in A],B)
    if d==len(A):return A[-1][4]
    for a,v,b,u in segments(A[d-1:d+1]):
        x=v-phi(a);y=u-phi(b)
        if x<B<=y:return phi(a+(B-x)*(b-a)/(y-x))
    raise ArithmeticError((len(A)-1,B))

def energy(A,B):
    best=max([F(0)]+[w for a,v,r,e,w in A if e<B])
    if B>=A[-1][1]:return A[-1][4]
    d=bisect_left([r[1] for r in A],B)
    if not d:return F(0)
    a,v=A[d-1][:2];b,u=A[d][:2]
    return max(best,phi(a+(b-a)*(B-v)/(u-v)))

def steps(A,B):
    if B<=A[-2][1]:
        return max([F(0)]+[w for a,v,r,e,w in A if e<B])
    if B>=A[-1][1]:return A[-1][4]
    a,v=A[-2][1],A[-1][1]
    return A[-2][4]+(A[-1][4]-A[-2][4])*(B-a)/(v-a)

def check(h):
    A=rows(h);intervals=[]
    for a,v,b,u in segments(A):
        intervals.extend([v,u,v-phi(a),u-phi(b)])
    th=sorted(set(intervals+[t[3] for t in A]+[F(1)]))
    probes=sorted(set(th+[(x+y)/2 for x,y in zip(th,th[1:])]))
    for B in probes:
        r=first_crossing(A,B);e=energy(A,B)
        if h<=25:assert r==direct(A,B)
        assert e==steps(A,B)<=r
    for d in range(2,h):
        assert A[d][3]<=A[d-1][1]
    jumps=[]
    for d in range(1,h):
        u,v,r,e,w=A[d];m=d-u
        if m<=F(1,2):
            jump=w-first_crossing(A,r)
            assert jump==(2*d-1)*(1-2*m)
            if jump:jumps.append((d,r,jump))
    r1=A[1][2]
    assert r1==F(1,2**h) and energy(A,r1)==first_crossing(A,r1)==0
    budget=(r1+min(A[2][2],A[2][3],A[1][1],F(1)))/2
    assert first_crossing(A,budget)>energy(A,budget)
    return dict(h=h,vertices=len(probes),unit_risk=first_crossing(A,F(1)),unit_nonnegative=energy(A,F(1)),
        split_inside_unit=[budget,first_crossing(A,budget),energy(A,budget)],jumps=jumps if h<=12 else len(jumps))

def fixed_L():
    # Terminal probabilities from uniform residues. Check attainable masses by Boolean subset sums.
    result={}
    for L in range(1,257):
        c={}
        for n in range(L):
            g=gcd(n,L);c[g]=c.get(g,0)+1
        assert min(c.values())==1 and c[L]==1
        bitmap=1
        for j in c.values():bitmap|=bitmap<<j
        assert bitmap.bit_length()==L+1
        if L&(L-1)==0:assert bitmap==(1<<(L+1))-1
        result[L]=dict(states=len(c),masses=bitmap.bit_count())
    return result

def example():
    # Sum the probabilities directly on Z / 15Z. The cost 7/15 uses the original input.
    x=[int(n%3==0)+2*int(n%5==0) for n in range(15)]
    assert sum(x)==11 and sum(i*i for i in x)==21
    assert F(sum(i*i-(i-1)**2 for i in x),15)==F(7,15)
    # Check simultaneous elimination of an independent random cap and the last activity.
    p,q=F(499,1000),F(7,10)
    J=[p**i*(1-p)**(6-i)*comb(6,i) for i in range(7)]
    t=sum(J[i]*((1-q)*min(i,3)+q*min(i,4)) for i in range(7))
    v=sum(J[i]*((1-q)*min(i,3)**2+q*min(i,4)**2) for i in range(7))
    assert phi(t)>0 and v-phi(t)<=1
    return dict(event_probability=p,cap4=q,risk=v-phi(t),loss=phi(t))

def main():
    T=[check(h) for h in [*range(2,41),51,52,64,128]]
    assert T[4]['unit_risk']==F(123,16) and T[4]['unit_nonnegative']==F(99,16)

    ans=dict(knot_tests=sum(t['vertices'] for t in T),cases=T,terminal=fixed_L(),finite_probability=example())
    emit(ans)

if __name__=='__main__':main()
