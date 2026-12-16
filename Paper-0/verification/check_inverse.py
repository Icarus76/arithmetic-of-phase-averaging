"""Paper 0. Self-contained checks for the finite examples.
Python 3.10+, run with -I -B -S -X utf8. No input or network needed.
Exact arithmetic is used for the intervals, steps, arithmetic inverses and
Gram identities. The DCT check uses both exact root sums and a floating test.
"""
import json
from math import pi, cos, isqrt, log, factorial, gcd, lcm, prod, sqrt
from itertools import product
from fractions import Fraction as F
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def atan(q,n):
    z=F(1,q)
    a=sum((-1)**k*z**(2*k+1)/(2*k+1) for k in range(n))
    b=a+(-1)**n*z**(2*n+1)/(2*n+1)
    return min(a,b),max(a,b)

def positive(z,step,n=40):
    a=2*sum(z**(step*k+1)/(step*k+1) for k in range(n))
    b=a+2*z**(step*n+1)/((step*n+1)*(1-z**step))
    return a,b

def cstar():
    a,b=atan(5,28); c,d=atan(239,10)
    lo=8*a-2*d; hi=8*b-2*c
    l=F(734095513758,10**12); r=F(734095513759,10**12)
    lowg=positive(l,4)[1]; highg=positive(r,4)[0]
    assert lowg<lo<hi<highg
    x=positive(l*l,2)[0]; y=positive(r*r,2)[1]
    assert F(120519757055,10**11)<x<y<F(120519757057,10**11)
    return dict(y_numerators=[l*10**12,r*10**12], y_scale=10**12,
                c_numerators=[120519757055,120519757057], c_scale=10**11)

def moebius(n):
    u=[0]*(n+1); u[1]=1
    for i in range(1,n+1):
        for k in range(2*i,n+1,i):
            u[k]-=u[i]
    assert all(abs(x)<=1 for x in u)
    return u

def check_inverse(L):
    mu=moebius(L)
    rows=[{L+1:1}]
    for a in range(1,L+1):
        z={a*i:mu[i] for i in range(1,L//a+1)}
        z[L+1]=-sum(z.values())
        rows.append(z)
    for j,row in enumerate(rows):
        for a in range(L+1):
            assert sum(v for d,v in row.items() if a%d==0)==int(a==j)
    M=max(sum(map(abs,row.values())) for row in rows)
    assert M==sum(map(abs,mu))+abs(sum(mu))
    assert L<=4*M<=8*L
    return M

def gram(L):
    G=[]
    for j in range(L+1):
        # Squared value, compared by integer cross-multiplication.
        k2=[k*k for k in range(L+1) if k!=j]
        den=prod(abs(j*j-x) for x in k2)
        assert den==((factorial(L-j)*factorial(L+j))//2 if j else factorial(L)**2)
        G.append((1+2*j*j)*F(prod(1+j*j+x for x in k2),den)**2)
    # Independently solve G X=I with fractions for small L.
    if L<=16:
        size=L+1
        A=[[F(1,1+i*i+j*j) for j in range(size)]+[F(i==j) for j in range(size)]
           for i in range(size)]
        for i in range(size):
            A[i]=[x/A[i][i] for x in A[i]]
            for k in range(size):
                if k==i: continue
                a=A[k][i]
                A[k]=[x-a*y for x,y in zip(A[k],A[i])]
        assert [A[i][size+i] for i in range(size)]==G
    D=max(G); j=G.index(D)
    # Bound log(D) by a series at a rational in [0,1/3].
    k=(D.numerator//D.denominator).bit_length()-1
    assert 2**k<=D<2**(k+1)
    z=(D-2**k)/(D+2**k)
    lo2,hi2=positive(F(1,3),2,20)
    # replace z by rounded endpoints to limit numerator size
    lo=F(int(z*10**20),10**20); hi=lo+F(1,10**20)
    lower=(k*lo2+positive(lo,2,20)[0])/(2*L)
    upper=(k*hi2+positive(hi,2,20)[1])/(2*L)
    x=int(10**6*lower+F(1,2));assert x==int(10**6*upper+F(1,2))
    e=len(str(D.numerator//D.denominator))-1
    assert 10**e<=D<10**(e+1)
    return [L,check_inverse(L),j,f"{x//10**6}.{x%10**6:06d}",e]

def dct(L):
    w=[(0.5 if j in (0,L) else 1.)/L for j in range(L+1)]
    err=0.
    for a,b in product(range(L+1),repeat=2):
        exact=F(int((a+b)%(2*L)==0)+int((a-b)%(2*L)==0),2)
        assert exact==(0 if a!=b else 1 if a in (0,L) else F(1,2))
        x=sum(w[j]*cos(pi*a*j/L)*cos(pi*b*j/L) for j in range(L+1))
        err=max(err,abs(x-float(exact)))
    Y=[sum((b+1)*cos(pi*b*j/(2*L))**2 for b in range(L+1)) for j in range(L+1)]
    for b in range(L+1):
        factor=(2 if b in (0,L) else 4)
        row=[factor*w[j]*cos(pi*b*j/L)-int(b==j==0) for j in range(L+1)]
        assert sum(map(abs,row))<=max(2*sqrt(2),3-2/L)+1e-12
        y=sum(a*x for a,x in zip(row,Y))
        err=max(err,abs(y-b-1))
    assert err<1e-8
    return err

def two_squares(X):
    counts=Counter(i*i+j*j for i,j in product(range(-isqrt(X),isqrt(X)+1),repeat=2)
                   if 1<=i*i+j*j<=X)
    S=sorted(counts)
    assert all(counts[k]>=4 for k in S)
    def reduced(q):
        q//=gcd(q,3)
        m=q
        for p in range(3,q+1,4):
            if any(p%d==0 for d in range(2,isqrt(p)+1)): continue
            t=q; a=0
            while t%p==0:t//=p; a+=1
            if a%2: m*=p
        return m
    for q in range(1,3*X+1):
        m=reduced(q)
        assert all((3*n%q==0)==(n%m==0) for n in S)
        assert (m in counts)==(m<=X)
    mu={1:1}
    for s in S[1:]:
        mu[s]=-sum(mu[d] for d in mu if s%d==0)
    assert max(map(abs,mu.values()))==1
    for n in S:
        for m in S:
            if m%n:continue
            assert m//n in counts
            assert sum(mu[m//d] for d in S if d%n==0 and m%d==0)==int(n==m)
    k=1<<(X.bit_length()-1)
    assert k>X/2 and counts[k]==4
    return [X,len(S),k]

def steps(diagonal,c=F(0)):
    n=len(diagonal)
    assert 0<=c<F(1,2) and all(0<=x<=1-c for x in diagonal)
    s=sum(x*x for x in diagonal)+(n**3-n)*c*c
    a=[s]
    for v in sorted((max(0,2*x-1) for x in diagonal),reverse=True):a.append(a[-1]-v)
    return a

def slice_parities():
    # For side length two, rank <=1 is equivalent to rank <=1 of at
    # least one of the three flattenings. Reduction mod 2 is necessary.
    # It is sufficient for a residue class: identical or zero binary
    # rows lift to the same rows over C. All tensors have slice rank <=2.
    points=list(product(range(2),repeat=3))
    strata=[[],[],[]]
    for v in product(range(2),repeat=8):
        rank=2 if any(v) else 0
        for ax in range(3):
            a,b=([z for z,p in zip(v,points) if p[ax]==t] for t in (0,1))
            if not any(a) or not any(b) or a==b:rank=min(rank,1)
        strata[rank].append(v)
    assert sum(map(len,strata))==256 and all(strata)
    cases=0
    for x,y,k in product(range(0,17,2),range(0,17,2),range(3)):
        X=[]
        for i,j,l in points:
            t=(x,y)[i]
            u=min(8,16-t)
            X.append(t if i==j==l else (0,u,(u if j!=i else u//2))[k])
        # Entries of X/16 lie in [0,1]. Closest even and odd integers
        # can be chosen as 0 and 1, independently for any fixed parity.
        best=10**6
        values=[]
        for group in strata:
            cost=min(sum((a-16*b)**2 for a,b in zip(X,v)) for v in group)
            best=min(best,cost)
            values.append(best)
        g=sorted([max(0,2*t-16) for t in (x,y)],reverse=True)
        assert values==[sum(a*a for a in X)-16*sum(g[:r]) for r in range(3)]
        cases+=1
    # Modulus one admits the nearest integer in A_0 at zero slice cost.
    errors=[]
    for pair in [(9,8),(12,7)]:
        errors.append(min(sum((t-12*a)**2 for t,a in zip(pair,w))
                          for w in product(range(-1,3),repeat=2)))
    assert errors==[25,25]
    return dict(rank_strata=list(map(len,strata)),targets=cases,
                modulus_one_errors_over_144=errors)

def heat_forms():
    # For t=k log(2)/4, all entries and both exponential factors are
    # rational. Replace zeta(2) by a smaller partial sum, so the lower
    # bound being checked is slightly stronger. Positive definiteness
    # of G-lower*I is tested by exact Schur complements.
    cases=0
    for X in (1,2,3,4,5,8,10,16,25,32,50):
        h=Counter(i*i+j*j for i,j in product(range(-isqrt(X),isqrt(X)+1),repeat=2)
                  if 1<=i*i+j*j<=X)
        S=sorted(h)
        z=sum(F(1,i*i) for i in range(1,X+2))
        r=S.index(1<<(X.bit_length()-1))
        for k in range(4):
            w={n:F(h[n]**2,n**4*2**(2*k*n)) for n in S}
            G=[[sum((w[n] for n in S if n%a==n%b==0),F(0))
                for b in S] for a in S]
            lower=F(16,X**4*2**(2*k*X))/(z*z)
            assert G[r][r]<=F(256,X**4*2**(k*X))
            for j in range(len(S)):G[j][j]-=lower
            for j in range(len(S)):
                assert G[j][j]>0
                for i in range(j+1,len(S)):
                    if not G[i][j]:continue
                    f=G[i][j]/G[j][j]
                    for t in range(j+1,len(S)):G[i][t]-=f*G[j][t]
            cases+=1
    return cases

def probes():
    # Exact Fourier coefficients of the normalized Fejer construction.
    for L in range(1,31):
        ns=Counter(a-b for a,b in product(range(L+1),repeat=2))
        coeff={m:int(m==0)-F(2*c,(L+1)**2) for m,c in ns.items()}
        v0=2*coeff[0]-sum(coeff.values())
        assert sum(coeff.values())==-1 and v0==3-F(4,L+1)
        assert v0+sum(2*coeff[j] for j in range(1,L+1))==coeff[0]
    mu=moebius(300)
    sizes=[sum(map(abs,mu[:L+1]))+abs(sum(mu[:L+1])) for L in range(1,301)]
    assert sizes==sorted(sizes) and all(L<=4*x<=8*L for L,x in enumerate(sizes,1))
    # Bound inverse Vandermonde row sums using two alternating Taylor
    # truncations of exp(-x), 0<=x<=1, and a lower bound on exp(1).
    e=sum(F(1,factorial(k)) for k in range(11))
    for L in range(1,13):
        bounds=[]
        for b in range(L+1):
            x=F(b*b,L*L)
            hi=sum((-x)**j/factorial(j) for j in range(23))
            bounds.append((hi-x**23/factorial(23),hi))
        for b in range(L+1):
            row=F(1)
            for j in range(L+1):
                if b==j:continue
                gap=bounds[min(b,j)][0]-bounds[max(b,j)][1]
                assert gap>0
                row*=(1+bounds[j][1])/gap
            assert row<=2*(2*e**3)**L
    for L in range(8,41):
        m=L//8; n=2*m; a=L-n
        v=[F(a**(2*n),prod(j*j-k*k for k in range(a,L+1) if k!=j))
           for j in range(a,L+1)]
        for i in range(n+1):
            assert sum(c*j**(2*i) for c,j in zip(v,range(a,L+1)))==a**(2*n)*int(i==n)
        assert abs(v[m])>=F(9,4)**(2*m)
        assert n**n<=e**n*factorial(n)
    return dict(Fejer_degrees=30,M_indices=300,Vandermonde_sizes=12,divided_differences=33)

def finite():
    # Full unit rectangles including the degenerate dimensions.
    tested=0
    for h,k in product(range(1,20),repeat=2):
        N=h*k; areas={i*j for i in range(1,h+1) for j in range(1,k+1)}
        if N>1:assert N-max(areas-{N})==min(h,k)
        for B in range(1,N+1):
            assert 2*max(x for x in areas if x<=B)>=B
            tested+=1
    plus=steps([F(x,14) for x in (11,11,8)])
    minus=steps([F(x,14) for x in (9,9,12)])
    assert [98*x for x in plus]==[153,97,41,27]
    assert [98*x for x in minus]==[153,83,55,27]
    assert [next(i for i,z in enumerate(row) if 98*z<=90) for row in (plus,minus)]==[2,1]
    for k,l in product((1,2,3),repeat=2):
        assert int(4*(l-k)%25==0)+int(4*(l+k)%25==0)==int(k==l)
    for i,j,k in product((1,2,3),repeat=3):
        assert (i+3*j==4*k)==(i==j==k)
    betas=[F(1,6),F(1,6),-F(1,3)]
    for a,target in [(1,(11,11,8)),(3,(9,9,12))]:
        p=F(1,2**a); q=F(1,2**(4-a)); den=F(15,16)
        assert [15*(p+q+b*(p-q))/den for b in betas]==list(target)
    baseline=steps([F(h,20) for h in (12,14,16)],F(2,20))
    assert [100*x for x in baseline]==[173,113,73,53]
    recovered=[(1+a-b)/2 for a,b in zip(baseline,baseline[1:])]
    assert [20*x-2 for x in recovered]==[14,12,10]
    assert 400*(baseline[0]-sum(x*x for x in recovered))/24==4
    for triple in ((1,4,4),(2,2,5)):
        assert steps([F(x,12) for x in triple])==[F(33,144)]*4
    return dict(rectangle_budgets=tested,shift_loops=27,
                plus=plus,minus=minus,center_steps=baseline)

if __name__=='__main__':
    print(json.dumps(dict(extremum=cstar(),gram_rows=[gram(2**k) for k in range(2,9)],
        max_dct_residual=max(dct(L) for L in [1,2,3,5,8,12,16,24,32,64]),
        visible=[two_squares(X) for X in (8,25,49,100,256,512)], finite=finite(),
        supplement=dict(slice=slice_parities(),heat_forms=heat_forms(),probes=probes())),indent=2,default=str))
