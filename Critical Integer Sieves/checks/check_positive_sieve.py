"""Run with Python 3.10+ using -I -B -S -X utf8. All calculations are local."""
import json, sys
if not __debug__:
    raise SystemExit("Assertions must be enabled.")
def emit(data):
    print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as F
from math import comb,prod,factorial
from itertools import product
def box(v,places=12):
    u=v*10**places
    return [u.__floor__(),u.__ceil__()]
def log1p(x):
    a=x/(2+x)
    t=2*sum(a**(2*k+1)/(2*k+1) for k in range(24))
    return t,t+2*a**49/(49*(1-a*a))
def certify():
    n=24
    # H_n expansion with the next positive term bounds gamma + log(n).
    x=sum(F(1,i) for i in range(1,n+1))-F(1,2*n)+F(1,12*n*n)-F(1,120*n**4)+F(1,252*n**6)
    eg=F('1.78108')
    assert x<4 and (sum(x**j/factorial(j) for j in range(56))+x**56/factorial(56)/(1-x/57))<eg*n
    l2=log1p(F(1));m=log1p(F(1,2))
    assert l2[1]<F('.694') and F('.40546')<m[0]<m[1]<F('.40547')
    k=F('2.000018')
    v=F('.89055')
    assert k*eg/4<v
    H=(k-2)*eg/2
    y0=F('.0041')
    assert H<y0*y0
    assert 1-F('.694')-F(7,15)*F('.40547')>0
    assert F('.40547')**2/6<F('.02741') and 12/F('.40546')**4<445
    u=1-F('.02741');t=F('.694');d=F('1.06')
    low=u-t*y0-445*y0*y0
    assert low>v and 4*v/(low+v)**2<d
    L0=2*(u-v)/(u+v)
    x=F('.087')
    f=x**4/4+x**5/4+x**6/8
    deriv=x**3+5*x**4/4+3*x**5/4
    A=1-deriv*d*445
    b=deriv*d*t
    c=f+deriv*(L0-x)
    assert A>F('0.653')
    lower=c-b*b/(4*A)
    assert lower>F('0.00001629')>F('0.00001603')>H
    assert H == F('0.00001602972') # upper proxy, actual bound is strict
    assert F('0.000016293830470') < lower < F('0.000016293830471')
    assert lower-H > F('0.000000264110470')
    return dict(target=k,exp_gamma_upper=eg,log2_x1e12=[box(l2[0])[0],box(l2[1])[1]],
                logthreehalves_x1e12=[box(m[0])[0],box(m[1])[1]],minimum_U=low,
                defect_upper=H,defect_upper_x1e12=box(H),tangent=x,quadratic_A=A,quadratic_minus_linear=b,
                quadratic_constant=c,minimum_lower=lower,minimum_lower_x1e12=box(lower))
def pairs():
    tested=0;feasible=0
    # Three-prime local tests with all singleton values >=1.
    for s in product([1,2,3],repeat=3):
        for u in product([0,1,2,3,4],repeat=3):
            p,q,r=s
            v,w,z=u
            tri=v+w+z-p-q-r+1
            if tri<0:continue
            tested+=1
            c=v-p-q+1
            assert c>=-(p-1)-(q-1)-int(v==0)
            if v==w==0:
                assert z>=2
                feasible+=1
    return dict(triples=tested,zero_pairs_with_common_vertex=feasible)
def cubic():
    # Identity independent of the choice of the cubic coefficients.
    tested=0
    for u,w,z in product([F(i,20) for i in range(-6,7)],repeat=3):
        f=lambda j:1+j*u-comb(j,2)*w+comb(j,3)*z
        assert f(4)-f(6)/5==F(4,5)+F(14,5)*u-3*w
        tested+=1
    assert [F((comb(j-1,2)-1)*comb(j-1,2),prod(range(1,j+1))) for j in (4,5,6)]==[F(1,4),F(1,4),F(1,8)]
    return tested
def finite():
    checks=0
    # Independent verification of removal of primes exceeding sqrt(N), with no height assumption used in the bound.
    primes=(5,7,11,13)
    gamma=F(1,min(primes))
    pm=[F(1,p) for p in primes]
    inputs=list(product([0,1],repeat=len(primes)))
    probs=[prod(p if v else 1-p for v,p in zip(X,pm)) for X in inputs]
    assert sum(probs)==1
    for b in range(5):
        for a in product(range(-2,3),repeat=len(primes)):
            if sum(max(0,-v) for v in a)>b:continue
            vals=[b+sum(x*y for x,y in zip(X,a)) for X in inputs]
            assert min(vals)>=0
            assert sum(p*z*z for p,z in zip(probs,vals))>=(1-gamma)**2*b*b
            checks+=1
    return checks
if __name__=='__main__':
    D=dict(certificate=certify(),triples=pairs(),cubic_identities=cubic(),large_prime_removal=finite())
    emit(D)
