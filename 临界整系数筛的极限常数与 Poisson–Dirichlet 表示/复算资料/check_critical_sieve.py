"""Run with Python 3.10+ using -I -B -S -X utf8. All calculations are local."""
import json, sys
if not __debug__:
    raise SystemExit("Assertions must be enabled.")
def emit(data):
    print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from math import comb, factorial, prod
from fractions import Fraction as Q
from itertools import product
from random import Random
a=Q(13,50)
h=Q(28,25)
b=Q(23,10)
d=Q(13,2)
e=Q(18,5)
f=Q(91,20)
g=Q(15,2)
def P1(t):return b+d*(t-a)
def Q2(t):return f+g*(t-2*a)
def R2(t):return 2*b+d*(t-2*a)-2*h
def L3(t):return 2*h+3*f+2*g*(t-3*a)
def R3(t):return 3*b+d*(t-3*a)+3*e-2*h
def terminal(z,v,C):return max(0,z-C/v,2*z-4/v,3*z-9/v)
def ceilQ(z):return -((-z.numerator)//z.denominator) if isinstance(z,Q) else int(z)
SCALE=10**12
def over(z):return ceilQ(z*SCALE)
def expcheck():
    t=sum(Q(1,i) for i in range(1,17))-Q(1,32)+Q(1,12*16**2)
    n=30
    bound=(sum(t**j/factorial(j) for j in range(n))+t**n/factorial(n)/(1-t/(n+1)))/16
    assert bound<Q(891,500)
    return over(bound)
E0=Q(891,500)*a
base=2*h-h*h*E0
assert P1(a)>=2*h and e>=2*h
assert all(Q2(t)>=R2(t) for t in (2*a,1-a))
assert max(2*h,R2(1),L3(1),R3(1))*a<6
def integral(n,cs):
    assert n%50==0
    A=n*a.numerator//a.denominator
    # lo[i], hi[i] bound log(i/A). Sum right or left rectangles for 1/x.
    lo=[0]*(n+1);hi=[0]*(n+1)
    for i in range(A+1,n+1):
        lo[i]=lo[i-1]+SCALE//i
        hi[i]=hi[i-1]+(SCALE+i-2)//(i-1)
    loss={C:[0,0,0] for C in cs}
    for i in range(A,n):
        x=Q(i,n);y=Q(i+1,n)
        v=1-x;w=1-y
        if i<n-A:
            U=min(E0,2*v-a-w*Q(lo[n-i-1],SCALE)+max(0,v-2*a)**3/(12*a*a))
            assert U>0
            L=max(0,2*h-P1(x)+P1(y)**2*U/4)/x
            if i>=2*A:
                J=max(0,2*h-e+e*e*U/4,R2(y)-Q2(x)+Q2(y)**2*U/4)
        if i>=2*A:pair_measure=Q(hi[i+1-A],SCALE)/x
        if i>=3*A:triple_measure=(y-3*a)**2/(12*a*a*(x-2*a))
        for C in cs:
            if i>=n-A:
                L=terminal(2*h,v,C)/x
                J=terminal(max(2*h,R2(y)),v,C)
            loss[C][0]+=over(L)
            if i>=2*A:loss[C][1]+=over(J*pair_measure)
            if i>=3*A:loss[C][2]+=over(terminal(max(L3(y),R3(y)),v,C)*triple_measure)
    rows=[]
    for C in cs:
        z=loss[C]
        result=base-sum(z)*Q(1,SCALE*n)
        rows.append(dict(input=str(C),upper_units=[ceilQ(Q(l,n)) for l in z],
                         lower_units=(result*SCALE).__floor__(),lower=result))
    return rows
def check_direct():
    # Check the exact aggregation of the signs by summing over all subsets, on synthetic rational t.
    ts=[Q(j,100) for j in (26,27,30,31,34,41,48,53,61,75)]
    r=[Q(1,p+1) for p in (101,113,137,139,151,181,193,211,257,269)]
    masks=[m for m in range(1<<len(ts)) if sum(t for i,t in enumerate(ts) if (m>>i)&1)<=1]
    deg={m:m.bit_count() for m in masks}
    s={m:sum(t for i,t in enumerate(ts) if (m>>i)&1) for m in masks}
    W={m:prod(p for i,p in enumerate(r) if (m>>i)&1) for m in masks}
    rng=Random(20261216)
    for _ in range(15):
        c={m:rng.randrange(-3,4) for m in masks};c[0]=1
        shifts={m:sum(W[u]/W[m]*c[u] for u in masks if m!=u and m&u==m) for m in masks}
        def rate(m):
            if deg[m]==1:return P1(s[m]),0
            assert deg[m]==2
            return e,Q2(s[m])
        for m in masks[1:]:
            X=c[m];Xn=max(-X,0);Xp=max(X,0)
            P=2*h;R=-2*h
            for u in masks[1:]:
                if u&m==u and u!=m:
                    p,q=rate(u);P+=q;R+=p
            if deg[m]==1:assert (P,R)==(2*h,-2*h)
            if deg[m]==2:assert (P,R)==(2*h,R2(s[m]))
            if deg[m]==3:assert (P,R)==(L3(s[m]),R3(s[m]))
            if s[m]<1-a and deg[m]<=2:
                p,q=rate(m);z=shifts[m];U=E0
                assert (X+z)**2/U-P*Xn-R*Xp>=-max(0,P-p+p*p*U/4,R-q+q*q*U/4)-p*max(z,0)-q*max(-z,0)
    return len(masks)
N=20000
steps=integral(N,[Q(1),Q(143,100),Q(145,100),Q(1456,1000)])

assert steps[0]['lower']>Q(143,100) and steps[1]['lower']>Q(145,100)
assert steps[2]['lower']>Q(1456,1000)
assert steps[3]['lower']==Q(29125495822565163,20000000000000000)>Q('1.45627')
emit(dict(mesh=N,scale=SCALE,exp_gamma_upper_units=expcheck(),base=base,
    exact_synthetic_masks=check_direct(),inputs=dict(a=a,h=h,b=b,d=d,e=e,f=f,g=g),iterations=steps))
