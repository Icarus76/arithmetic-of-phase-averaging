"""Independent checks for Paper III, using only exact rational arithmetic.

Rebuild the integral bound with midpoints BELOW and trapezoids ABOVE the
integral of 1/x (by convexity), and a second harmonic-number bound.
No files are read. Execute with assertions enabled.
"""
from fractions import Fraction as F
from math import factorial, comb, gcd, lcm, prod
from itertools import product
import json

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

def ceiling(x):
    return -((-x.numerator)//x.denominator)

def check_three():
    # Compare period, lcm form and divisor coordinates with no fitted constants.
    best = None
    count = 0
    for u, v in product(range(-6,7), repeat=2):
        coeff = {1:F(1),2:F(u),3:F(v)}
        vals = [sum(coeff[q] for q in coeff if n%q==0) for n in range(6)]
        by_period = sum(x*x for x in vals)/6
        by_lcm = sum(a*b/lcm(q,r) for q,a in coeff.items() for r,b in coeff.items())
        y = {j:sum(t/q for q,t in coeff.items() if q%j==0) for j in coeff}
        assert by_period == by_lcm == y[1]**2+y[2]**2+2*y[3]**2
        assert y[1]-y[2]-y[3]==1 and (by_period*6).denominator==1
        if best is None or best > by_period:
            best = by_period
        count += 1
    assert best == F(1,2)
    coeff = [F(1),-F(4,5),-F(3,5)]
    real = sum(a*b/lcm(q,r) for q,a in enumerate(coeff,1) for r,b in enumerate(coeff,1))
    assert real == F(2,5)
    return dict(real=real, integer=best, integer_vectors=count)

def integral_audit(n=20000):
    a, u = F(13,50), F(28,25)
    S0 = a*F(891,500)
    B = 10**16
    cut = int(a*n)
    assert F(cut,n)==a
    lo, hi = [0]*(n+1), [0]*(n+1)
    # Each cell for log(k/(k-1)) uses the midpoint and trapezoid for 1/x.
    for k in range(cut+1, n+1):
        lo[k] = lo[k-1] + 2*B//(2*k-1)
        hi[k] = hi[k-1] + ceiling(B*F(2*k-1,2*k*(k-1)))
    def slopes(k, t):
        if k == 1:
            return F('2.3')+F('6.5')*(t-a), F(0)
        assert k==2
        return F('3.6'), F('4.55')+F('7.5')*(t-2*a)
    def incoming(k,t):
        # Recover the total by summing over proper subsets at equal marks,
        # valid for the affine slopes chosen in the manuscript.
        L,R=2*u,-2*u
        for j in range(1,k):
            P,Q=slopes(j,t*j/k)
            L += comb(k,j)*Q
            R += comb(k,j)*P
        return L,R
    common, late = [0,0,0], []
    for k in range(1,4):
        for i in range(k*cut,n):
            x,y=F(i,n),F(i+1,n)
            v,w=1-x,1-y
            if k==1:
                density=1/x
            elif k==2:
                density=F(hi[i+1-cut],B)/x
            else:
                density=(y-3*a)**2/(12*a*a*(x-2*a))
            L,R=incoming(k,y)
            if i<n-cut:
                # Split the increasing and decreasing parts to bound the entire cell.
                s=min(S0,2*v-a-w*F(lo[n-i-1],B)+max(v-2*a,0)**3/(12*a*a))
                px,qx=slopes(k,x)
                py,qy=slopes(k,y)
                assert px>=L and qx>=R
                debit=max(0,L-px+py**2*s/4,R-qx+qy**2*s/4)
                common[k-1]+=ceiling(debit*density*B)
            else:
                z=max(L,R)
                assert z*v<6
                fixed=max(0,2*z-4/v,3*z-9/v)
                common[k-1]+=ceiling(fixed*density*B)
                late.append((k-1,density,z,1/v,fixed))
    baseline=2*u-u*u*S0
    last=F(1)
    answers=[]
    for C in [F(1),F('1.43'),F('1.45'),F('1.456')]:
        assert last >= C
        totals=common.copy()
        for j,den,z,inv,fixed in late:
            totals[j]+=ceiling(max(z-C*inv-fixed,0)*den*B)
        last=baseline-F(sum(totals),B*n)
        answers.append(dict(input=C,lower=last,lower_times_1e12=int(last*10**12)))
    assert last>F('1.45627')
    return dict(mesh=n, scale=B, iterations=answers)

def defect_audit():
    # Bound gamma without the digamma expansion.
    def logs(x):
        u=(x-1)/(x+1)
        s=sum(2*u**j/j for j in range(1,34,2))
        return s,s+2*u**35/(35*(1-u*u))
    lo,hi=logs(F(2))
    a,b=logs(F(3,2))
    n=1024
    # log(1+1/k) - 1/(k+1) >= 1/(2(k+1)^2).
    g=sum(F(1,k) for k in range(1,n+1))-10*lo-F(1,2*(n+1))
    x=F('0.577217')
    assert g < x
    EG=sum(x**j/factorial(j) for j in range(18))+x**18/factorial(18)/(1-x/19)
    upper=F('1.78108')
    assert EG < upper
    y=F('0.0041')
    K=F('2.000018')
    v=F('0.89055')
    U=F('0.97259')
    q=F('0.694')
    assert hi<q and 1-b*b/6>U and 12/a**4 <445 and 1-hi-7*b/15>0
    assert K*upper/4<v
    cap=(K-2)*upper/2
    assert cap<y*y
    low=U-q*y-445*y*y
    assert low>v and 4*v/(v+low)**2<F('1.06')
    t=F('0.087')
    # Reconstruct all three polynomial coefficients by finite differences.
    def poly(Y):
        ell=2*(U-v)/(U+v)-F('1.06')*(q*Y+445*Y*Y)
        out=Y*Y
        for j in (4,5,6):
            f=comb(j-1,2)
            out+=F(f*(f-1),factorial(j))*(t**j+j*t**(j-1)*(ell-t))
        return out
    C=poly(F(0)); A=(poly(F(1))+poly(F(-1)))/2-C
    linear=poly(F(1))-C-A
    assert A>F('0.653')
    minimizer=-linear/(2*A)
    minimum=poly(minimizer)
    assert minimum-cap>F('0.000000264110470')
    return dict(defect_cap=cap, tangent_minimum=minimum, difference=minimum-cap)

def finite_primes():
    # Check exact conditioned-state masses, including repeated small factors.
    results=[]
    for n in range(2,13):
        period=lcm(*range(1,n+1))
        primes=[p for p in range(2,n+1) if all(p%j for j in range(2,p))]
        coeff=[1]+[((7*j+2*n)%5)-2 for j in range(2,n+1)]
        lcm_cost=sum(F(a*b,lcm(q,r)) for q,a in enumerate(coeff,1) for r,b in enumerate(coeff,1))
        exact=F(sum(sum(c for q,c in enumerate(coeff,1) if u%q==0)**2 for u in range(period)),period)
        assert exact==lcm_cost
        large=[p for p in primes if p**3>n]
        prod0=prod(1-F(1,p) for p in primes)
        sub=F(0)
        for hits in product((0,1),repeat=len(large)):
            val=prod(p for p,v in zip(large,hits) if v)
            sub+=prod0*sum(c for q,c in enumerate(coeff,1) if val%q==0)**2/val
        assert sub<=exact
        results.append([n,period,exact,sub])
    return results

if __name__=='__main__':
    print(json.dumps(dict(three=check_three(), periods=finite_primes(),
                          three_levels=integral_audit(),defect=defect_audit()),
                     default=str,indent=2))
