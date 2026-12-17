"""Finite proof for the D16+ root graph, using only integers. Python 3.10+.
Run with python -I -B -S -X utf8 check_roots.py
Filenames and the order of a possible enumeration of roots play no role.
"""
from itertools import combinations
from collections import Counter
from functools import lru_cache
from math import comb
import json
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# Maximum squared degree sum of an ordinary simple graph.
@lru_cache(None)
def D(n,j):
    if j==0:return 0
    assert 1<=j<=comb(n,2)
    best=0
    if j<=comb(n-1,2):
        best=D(n-1,j)
    if j>=n-1:
        k=j-n+1
        best=max(best,n*(n-1)+4*k+D(n-1,k))
    return best

@lru_cache(None)
def M(s):
    j,r=divmod(s,4)
    return 16*D(16,j) if r==0 else 4*((4-r)*D(16,j)+r*D(16,j+1))-2*r*(4-r)

# U times 3360. Multiplication by 3360/56, 3360/480 is exact.
def bound(a,b):
    return (2562*a*b+21*(a*(480-a)+b*(480-b))
           +330*(4*M(a)+4*M(b)-a*a-b*b))

# The 2^15 possible sequences obtained by adding one isolated or universal vertex.
# We will also verify M for all cardinalities directly by counting partial edges.
def threshold_lists(targets):
    w={n:set() for n in targets}
    best=[0]*481
    for code in range(1<<15):
        d=[0]*16
        for j in range(1,16):
            if code>>(j-1)&1:
                d[j]+=4*j
                for i in range(j):d[i]+=4
        s=sum(d)//2; norm=sum(v*v for v in d)
        best[s]=max(best[s],norm)
        if s in w:w[s].add(tuple(sorted(d,reverse=True)))
        if s==480:continue
        omitted={(d[i],d[j]) for j in range(1,16) if not (code>>(j-1)&1) for i in range(j)}
        peak=max(a+b for a,b in omitted)
        for r in (1,2,3):
            best[s+r]=max(best[s+r],norm+2*r*peak+2*r*r)
            if s+r not in w:continue
            for a,b in omitted:
                p=d.copy();p.remove(a);p.remove(b);p.extend((a+r,b+r))
                w[s+r].add(tuple(sorted(p,reverse=True)))
    # Each value below is attained by a threshold graph, possibly with
    # one omitted pair reinserted with multiplicity 1, 2, or 3.
    assert all(best[s]==M(s) for s in range(481))
    return w,best

def sums(v):
    a=[0]
    for x in sorted(v,reverse=True):
        for _ in range(4):a.append(a[-1]+x)
    return a

# Maximal possible distance to the indicated reference set from the score constraint.
def distance(v,b,h,star,cutoff):
    g,t=[],[]
    for i,j in combinations(range(16),2):
        inside=i<h if star else j<16-h
        (g if inside else t).append(v[i]+v[j])
    g=sums(g);t=sums(t)
    for k in range(max(0,b+1-len(t)),min(b+1,len(g))):
        if g[k]+t[b-k]>=cutoff:
            return b+len(g)-1-2*k
    return -1

def forward():
    # Duplicate all size tests without optimizing away any smaller product.
    pairs=[]; best_inv=(0,0,0)
    for a in range(1,481):
        for b in range(a,481):
            u=bound(a,b)
            if a*b<68864:best_inv=max(best_inv,(u,a,b))
            if a*b<=57600 and u>=3360*48941:
                slack=(u-3360*48941)//1320
                pairs.append((a,b,slack))
    assert len(pairs)==16 and best_inv[0]<57600*3360
    w,most=threshold_lists(sorted({b for a,b,sl in pairs}))
    out=[]
    empty=[0,0]
    for a,b,sl in pairs:
        assert 24<=a<=480 and 0<=b<=456
        assert 213<=a<=225 and 256<=b<=270
        assert abs(a-216)<=9<38
        assert min(264-220,220-182)>23
        assert min(184-146,146-102)>abs(a-216)
        cutoff=M(b)-sl
        valid=[v for v in w[b] if sum(y*y for y in v)>=cutoff]
        k12=s5=-1
        for v in valid:
            t=distance(v,b,4,False,cutoff)
            if t==-1:
                empty[0]+=1
                continue
            if t<38:
                k12=max(k12,t);continue
            assert (a,b)==(219,263)
            t=distance(v,b,5,True,cutoff)
            if t==-1:
                empty[1]+=1
                continue
            assert 0<=t<=7
            assert min(220-186,186-146)>t
            assert min(220-180,180-146)>abs(a-220)
            s5=max(s5,t)
        assert 0<=k12<=23
        # With the other side fixed use its best response. Bound the
        # bilinear error between two inserted/deleted sets by their product.
        p=a-216;q=b-264
        cap=48576+p*(182 if p>=0 else 220)+q*(146 if q>=0 else 184)+max(0,p*q)
        assert cap<=48940
        if s5>=0:
            assert a==219 and b==263
            assert 48400-220+146*3<=48940
        out.append([a,b,sl,len(valid),k12,s5,cap])
    vectors=sum(row[3] for row in out)
    assert vectors==63 and empty==[0,0]
    return dict(threshold_vectors=vectors,empty_distance_sets=empty,
                attained_degree_bounds=len(most),
                recurrence_rows=[D(16,j) for j in range(121)],
                max_degree_squares=most, candidate_rows=out,
                largest_U_times_3360_below_68864=best_inv)

def witness():
    # Exact scalar products using roots with entries in {0,1,-1}.
    roots=[]
    for i,j in combinations(range(16),2):
        for p in (-1,1):
            for q in (-1,1):
                v=[0]*16;v[i]=p;v[j]=q
                roots.append((i,j,v))
    def dot(x,y):return sum(a*b for a,b in zip(x[2],y[2]))
    def hits(S,T):return sum(dot(x,y)==0 for x in S for y in T)
    C=[x for x in roots if x[1]<12]
    H=[x for x in roots if x[1]>=12]
    assert len(C)==264 and len(H)==216 and hits(C,H)==48576
    f=hits(C,H+C[:2])
    assert f==48940
    E=[x for x in roots if x[1]<5][:32]
    J=[x for x in H if 5<=x[0]<12][:18]
    assert [hits(E,C),hits(H,J),hits(E,J)]==[32*182,18*146,32*18]
    a=H+E;b=C+J
    assert hits(a,b)==57604 and len(a)*len(b)==69936
    return dict(H_D_57600=f,D_D_57600=175680-f,reverse_example=[len(a),len(b),hits(a,b)],
                gap_numerator=8660,gap_denominator=175680)

if __name__=="__main__":
    print(json.dumps(dict(proof=forward(),witness=witness()),indent=2))
