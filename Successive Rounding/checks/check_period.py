"""Exact finite illustrations of Paper IV, Section 7 and Appendix E.

These calculations give one unit-energy witness and enclose 2/Psi(x).
They do not use an asymptotic estimate to certify any finite period.
"""
from fractions import Fraction as F
from itertools import product
from math import prod, isqrt
import json

if not __debug__:
    raise SystemExit("Keep Python assertions enabled.")

def enclosure(value, digits=10):
    scale = 10**digits
    lo = (value * scale) // 1
    return [lo, -((-value * scale)//1)]

def exponent(x):
    # log(1/(2x)) = 2*atanh((1-2x)/(1+2x)), using a positive tail bound.
    t=(1-2*x)/(1+2*x)
    n=96
    l=2*sum(t**(2*i+1)/(2*i+1) for i in range(n))
    u=l+2*t**(2*n+1)/((2*n+1)*(1-t*t))
    lo=1-2*x-2*x*u
    hi=1-2*x-2*x*l
    assert 0<lo<hi
    values=[enclosure(2/hi)[0],enclosure(2/lo)[1]]
    assert values[1]-values[0]==1
    return {"x":x, "coefficient_times_1e10":values}

def example():
    ps=[p for p in range(5,602) if all(p%d for d in range(2,isqrt(p)+1))]
    blocks=[[] for _ in range(5)]
    a=[F(1)]*5
    for p in ps:
        i=max(range(5),key=a.__getitem__)
        blocks[i].append(p)
        a[i] *= F(p-1,p)
    assert min(a)>F(3,4)
    blocks=[[3]]+blocks
    miss=[F(2,3)]+a
    assert [prod(F(p-1,p) for p in group) for group in blocks]==miss
    A=prod(a)
    def value(s):
        return max(0,2-(s[0] if s else 0)-2*sum(s[1:]))
    table={s:value(s) for s in product((0,1),repeat=6)}
    def moment(j):
        return sum(t**j*prod(1-w if bit else w for bit,w in zip(s,miss))
                   for s,t in table.items())
    mean=moment(1)
    energy=moment(2)
    assert moment(0)==1 and mean==F(5,3)*A<F(1,2) and energy==3*A<1
    trace=[]
    for k in range(5,-1,-1):
        parent={}
        gaps=[]
        for s in product((0,1),repeat=k):
            t=miss[k]*table[s+(0,)]+(1-miss[k])*table[s+(1,)]
            gap=F(1,2)-abs(t-value(s))
            assert gap>0
            gaps.append(gap)
            parent[s]=round(t)
            assert parent[s]==value(s)
        table=parent
        trace.append(dict(removed=k+1,minimum_margin=min(gaps),remaining_states=len(table)))
    assert table[()]==2
    loss=4-4*mean
    assert loss>F(9,4)
    M=3*prod(ps)
    return dict(groups=blocks,period=M,bits=M.bit_length(),miss=miss,trace=trace,
        min_miss_x1e10=enclosure(min(a)),A_x1e10=enclosure(A),
        mean=mean,energy=energy,energy_x1e10=enclosure(energy),loss=loss,
        loss_x1e10=enclosure(loss),direct=0,successive=2)

if __name__=="__main__":
    targets=[exponent(F(j,8)) for j in (1,2,3)]
    assert targets[1]["coefficient_times_1e10"]==[130355654130,130355654131]
    print(json.dumps(dict(rates=targets,example=example()),default=str,indent=2))
