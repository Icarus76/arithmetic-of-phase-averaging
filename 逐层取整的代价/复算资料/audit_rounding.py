"""Independent rational checks for successive rounding and the one-child change of measure.
No external data, generated files, or floating-point arithmetic are needed.
"""
import json
from fractions import Fraction as F
from itertools import product,groupby
from math import comb,gcd,prod
from functools import lru_cache

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

def near(x):
    x=F(x)
    return (2*x.numerator+x.denominator)//(2*x.denominator)

def Phi(x):
    t=abs(x)
    k=near(t)
    return 2*k*t-k*k

def risk15():
    # All residues. At the first step work with the gcd classes {1,3}.
    a=[int(n%3==0)+2*int(n%5==0) for n in range(15)]
    mids={d:[a[n] for n in range(15) if gcd(n,3)==d] for d in [1,3]}
    m={d:F(sum(v),len(v)) for d,v in mids.items()}
    z=near(F(sum(near(m[gcd(n,3)]) for n in range(15)),15))
    u=F(sum(a),15)
    direct=near(u)
    seq=F(sum((v-z)**2 for v in a),15)
    opt=F(sum((v-direct)**2 for v in a),15)
    assert seq==F(7,5) and opt==F(14,15) and seq-opt==F(7,15)
    # The possible successive error cosets are finite even at infinite height.
    assert Phi(max(abs(F(i,5)+F(j,3)) for i in range(-2,3) for j in range(-1,2)))==seq-opt
    return dict(means=m,z=z,raw=u,optimal=direct,sequential_risk=seq,risk=opt,extra=seq-opt)

def bits():
    ps=[521,523,541,547,557,127]
    co=[1]*5+[63]
    u=sum(F(c,p) for c,p in zip(co,ps))
    assert near(u)==1
    data={}
    for b in (8,9):
        x=F(0); trace=[]
        for i,(p,c) in enumerate(zip(ps,co)):
            Q=2**b if i<5 else 1
            m=x+F(c,p)
            x=F(near(Q*m),Q)
            assert abs(m-x)<F(1,2*Q)
            trace.append(x)
        data[b]=dict(final=x,excess=Phi(x-u),trace=trace)
    assert data[8]['excess']>F(1,100) and data[9]['excess']==0
    assert F(5,512)<F(1,100)<F(5,256)
    return data

@lru_cache(None)
def logs(x):
    # Certified natural logarithm, using 2*atanh((x-1)/(x+1)).
    if x<1:
        lo,hi=logs(1/x)
        return -hi,-lo
    v=(x-1)/(x+1)
    t=2*sum(v**j/j for j in range(1,64,2))
    return t,t+2*v**65/(65*(1-v*v))

def kernel():
    checks=0
    expansions=0
    for z in [F(1,16),F(1,8),F(1,4),F(1,3),F(7,16),F(49,100)]:
        psi_lo=1-2*z+2*z*logs(2*z)[0]
        for d in [F(1,9999), F(1,97), F(1,23),F(1,13),F(1,8),F(1,5),F(1,4)]:
            for a in [2*z,2*(1-z)]:
                mass=1-a*d
                ell=mass/(1-d)
                assert min(2*z,F(2,3))<=ell<=2 and min(2*z,F(2,3))<=a<=2
                entropy_hi=mass*logs(ell)[1]+a*d*logs(a)[1]
                entropy_lo=mass*logs(ell)[0]+a*d*logs(a)[0]
                assert 0<=entropy_lo<=entropy_hi<=d*psi_lo+2*d*d
                assert (a-1)**2/((1-a*d)*(1-d)**2)<=F(32,9)
                expansions+=1
            for j in (-50,-2,-1,0,1,2,57):
                a=2*z if j<=0 else 2*(1-z)
                worst=(F(1,2)-(1-d)*j)/d
                # Split the other mass over two consecutive integers, realizing
                # the limiting case of the original mean bound exactly.
                w=worst//1
                for k in (w,w-1,w-10):
                    rem=worst-w
                    P=(1-d,d*(1-rem),d*rem)
                    Q=(1-a*d,a*P[1],a*P[2])
                    D=(j,k,k+1)
                    assert sum(P)==sum(Q)==1
                    mu=sum(p*t for p,t in zip(P,D))
                    nu=sum(q*t for q,t in zip(Q,D))
                    assert mu<=F(1,2) and nu==a*mu+(1-a)*j<=z
                    checks+=1
    return dict(integer_tests=checks, rational_entropy_intervals=expansions)

def powers():
    # At each cap increase check an extremal density-two path and compare
    # its expected number of future active steps with the geometric bound.
    count=0
    for p in (2,3,5,7,11,17,19,37,101,257):
        for z in (F(1,5),F(2,5)):
            low=min(2*z,F(2,3))
            for jumps in product([1,2,3],repeat=5):
                continuation=F(1); reps=F(0)
                for i,b in enumerate(jumps):
                    if i: reps+=continuation
                    prob=F(1,p**b)
                    continuation*=min(2*prob,1-low*(1-prob))
                assert reps<=4/(p*low)
                count+=1
    return count

def binary_words():
    # Boolean inversion, direct enumeration of every coefficient.
    checks=0
    for n in range(1,6):
        words=[w for j in range(1,n+1) for w in product(range(3),repeat=j)
               if all(u!=v for u,v in zip(w,w[1:]))]
        for colors in product(range(3),repeat=n):
            phrases=[tuple(colors[i] for i in range(n) if (A>>i)&1) for A in range(1<<n)]
            contracted=[tuple(k for k,g in groupby(seq)) for seq in phrases]
            support=set()
            for w in words:
                arr=[]
                for seq in phrases:
                    it=iter(seq)
                    arr.append(int(all(letter in it for letter in w)))
                for i in range(n):
                    for A in range(1<<n):
                        if A&(1<<i):arr[A]-=arr[A^(1<<i)]
                for A,val in enumerate(arr):
                    expected=0 if contracted[A]!=w else (-1)**(A.bit_count()-len(w))
                    assert val==expected
                    if val:
                        assert A not in support
                        support.add(A)
                    checks+=1
            assert support==set(range(1,1<<n))
    return checks

def h6():
    # Direct truncations, no hull routine. Compare all supports of size <= 2.
    A=[]
    for d in range(7):
        mu,nu,en=[sum(F(comb(6,j),64)*f(j) for j in range(7))
                  for f in (lambda j:min(j,d), lambda j:min(j,d)**2,lambda j:max(0,d-j)**2)]
        w=Phi(mu)
        A.append((mu,nu,nu-w,en,w))
    ans=[]
    for mode in (2,3):
        candidates=[]
        for i,p in enumerate(A):
            if p[mode]>1:continue
            candidates.append((p[4],i,i,F(0)))
            for j,q in enumerate(A):
                if q[mode]<=1:continue
                r=(1-p[mode])/(q[mode]-p[mode])
                candidates.append(((1-r)*p[4]+r*q[4],i,j,r))
        ans.append(max(candidates))
    assert ans[0]==(F(311,40),2,4,F(9,10))
    assert ans[1]==(F(1771,272),3,4,F(8,51))
    assert Phi(F(89,32))==F(123,16) and A[3][4]==F(99,16)
    return ans

def right_ends():
    # Check the 4096-step construction again from its odd and even means.
    bound=17903
    sieve=bytearray([1])*(bound+1)
    sieve[:2]=bytes(2)
    for p in range(2,bound+1):
        if sieve[p]:
            for j in range(p*p, bound+1, p):sieve[j]=0
    primes=[p for p in range(2,bound+1) if sieve[p]]
    assert (len(primes),primes[-3:])==(2051,[17881,17891,17903])
    M=2**2047*27*prod(primes[2:-1])
    mu=F(3,8)+F(13,27)+sum(F(q-1,2*q) for q in primes[2:-1])
    assert F('1024.00128416')<mu<F('1024.00128417')
    excess=Phi(mu)
    assert F('1048578.62')<excess<F('1048578.64')
    assert M.bit_length()==27611 and 2044+3+len(primes[2:-1])+1==4096
    # Independent Cartesian enumeration of all feasible prices, no prefix recursion.
    small=primes[1:7]
    assert small==[3,5,7,11,13,17]
    counts=[]; mins=[]
    for E in range(4):
        lower=[]
        for fs in product(range(6),range(3),range(2),range(2),range(2),range(2)):
            t=2**E * prod(F(q,2)**f for q,f in zip(small,fs))
            if t>=9:continue
            cut=min(17891,int(17903*t/9))
            power=dict(zip(small,fs))
            excess_floor=sum(10**12//q**(1+power.get(q,0)) for q in primes if 3<=q<=cut)
            lower.append(F(1,2**E)+F(excess_floor,10**12))
        assert min(lower)>2
        counts.append(len(lower)); mins.append(min(lower))
    assert counts==[19,7,2,1]
    return dict(bits=M.bit_length(),mean_1e12=int(mu*10**12),excess_1e12=int(excess*10**12),
                counts=counts, minima=mins)

if __name__=='__main__':
    print(json.dumps(dict(residues=risk15(), bits=bits(), change_of_measure=kernel(),
                          prime_powers=powers(),word_coefficients=binary_words(),
                          six_steps=h6(),exact_period=right_ends()),default=str,indent=2))
