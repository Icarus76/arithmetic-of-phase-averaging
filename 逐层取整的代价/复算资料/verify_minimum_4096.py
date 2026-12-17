"""Integer certificates for The cost of successive rounding. Requires Python 3.10+."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
def emit(data): print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as F
from math import isqrt,prod
import hashlib
# Independent primality list by trial division.
p=[n for n in range(2,17904) if all(n%d for d in range(2,isqrt(n)+1))]
assert len(p)==2051 and p[-3:]==[17881,17891,17903]
A=10**12
def C(r):return (1<<(4096-r))*prod(p[:r])
M=9*C(2050)
assert C(2051)>M
# r=2049
cap=161019
assert F(M,C(2049))<cap and F(prod(p[1:9]),256)>cap
classes=[(191,1000,17,4),(1001,4000,4,8),(4001,9000,F(19,10),18),(9001,14000,F(5,4),53)]
for q in p[1:2049]:
    rate=min(F(q,2),F(p[2049],q))
    if q<=181:assert rate==F(q,2)
    elif q<=14000:
        rates=[v for a,b,v,c in classes if a<=q<=b]
        assert len(rates)==1 and rate>=rates[0]
for a,b,v,c in classes:assert v**(c+1)>cap
floor_sum=F(sum(A//v for v in p if 23<=v<=14000),A)
debit=sum(F(c,a) for a,b,v,c in classes)
assert floor_sum>F(1063,1000) and debit<F(4,100) and floor_sum-debit>1
# r=2050. Once a prime q<=17903*t/9 is necessarily present,
# its entire contribution, including any extra exponent, is retained.
small=[q for q in p if 3<=q<18]
assert small==[3,5,7,11,13,17]
rows=[]
def visit(E,i,f,t):
    if i<len(small):
        q=small[i];a=0
        while t<9:
            visit(E,i+1,f+[a],t)
            t*=F(q,2);a+=1
        return
    L=min(p[2049],(p[2050]*t.numerator)//(9*t.denominator))
    d=dict(zip(small,f))
    v=F(1,2**E)+F(sum(A//(q**(1+d.get(q,0))) for q in p if 3<=q<=L),A)
    assert 9*L<=t*p[2050] and L>=17
    assert L==p[2049] or 9*(L+1)>t*p[2050]
    assert v>2,(E,f,t,L,v)
    rows.append(dict(E=E,extra=f,price=t,cutoff=L,deficit_lower=v))
for E in range(4):visit(E,0,[],F(2**E))
assert F(p[2050],2)>9
# Matching input
den=8; num=6
for q in p[1:2050]:
    u=3 if q==3 else 1
    c=(q**u-1)//2
    for j in range(u,0,-1):
        w,r=divmod(c,q)
        assert 2*r<q and w==(q**(j-1)-1)//2
        c=w
    den,num=den*q**u,num*q**u+den*(q**u-1)
assert M==den*2**2044
assert 2044+2049+2+1==4096
mu=F(num,2*den)
assert F(1024)<mu<F(2049,2)
delta=2048*mu-1024**2
assert delta>1024**2
summary={e:dict(count=len([v for v in rows if v['E']==e]),min_deficit=min(v['deficit_lower'] for v in rows if v['E']==e)) for e in range(4)}
data=dict(h=4096,x='1/4',r=2050,prime=p[2049],base_bits=C(2050).bit_length(),min_bits=M.bit_length(),
   integer_bytes_sha256=hashlib.sha256(M.to_bytes((M.bit_length()+7)//8,'big')).hexdigest(),
   r2049_sum=floor_sum,r2049_subtract=debit,r2050_summary=summary,odd_primes=small,r2050_all=rows,
   mean_floor_12=(mu*A)//1,loss_floor_12=(delta*A)//1)
assert M.bit_length()==27611
assert len(rows)==sum(z["count"] for z in summary.values())
emit(data)
