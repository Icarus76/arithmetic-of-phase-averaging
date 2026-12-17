"""Paper II, Appendix E. Integer certificate for the inverse minimum.
Run with Python 3.10+ and assertions enabled. No imports from other files.
"""
from functools import lru_cache
from itertools import combinations
from math import comb
import json

if not __debug__:
    raise RuntimeError("Assertions are required.")

# Appendix D. Degree bound and spectral upper bound (times 3360).
@lru_cache(None)
def D(n, j):
    if not j:
        return 0
    ans = D(n-1, j) if j <= comb(n-1, 2) else 0
    k = j-n+1
    if k >= 0:
        ans = max(ans, n*(n-1)+4*k+D(n-1, k))
    return ans

@lru_cache(None)
def M(s):
    j, r = divmod(s, 4)
    if r == 0:
        return 16*D(16, j)
    return 4*((4-r)*D(16, j)+r*D(16, j+1))-2*r*(4-r)

def spectral(a, b):
    return 2562*a*b+21*(a*(480-a)+b*(480-b))+330*(4*M(a)+4*M(b)-a*a-b*b)

# Enumerate threshold graphs. Store degrees multiplied by four and omitted pairs.
@lru_cache(None)
def graphs(n, j):
    if j < 0 or j > comb(n, 2):
        return []
    if n == 1:
        return [((0,), ())]
    missing = tuple((i,n-1) for i in range(n-1))
    return ([(v+(0,), p+missing) for v,p in graphs(n-1, j)]
            + [(tuple(x+4 for x in v)+(4*(n-1),), p)
               for v,p in graphs(n-1, j-n+1)])

@lru_cache(None)
def vectors(s):
    j, r = divmod(s, 4)
    out = set()
    for v,p in graphs(16, j):
        if not r:
            out.add(tuple(sorted(v)))
        else:
            for a,b in {(v[i],v[l]) for i,l in p}:
                u = list(v)
                u.remove(a)
                u.remove(b)
                u.extend((a+r,b+r))
                out.add(tuple(sorted(u)))
    return sorted(out)

def norm2(v):
    return sum(t*t for t in v)

def linear(w, m):
    """Sum of m least support scores, each available four times."""
    j,r = divmod(m, 4)
    s = sorted(a+b for a,b in combinations(w, 2))
    return 4*sum(s[:j])+(r*s[j] if r else 0)

@lru_cache(None)
def tables(i):
    """L(i,j), W(i,j) for all 0 <= j <= 120."""
    low, high = [10**9]*121, [-10**9]*121
    for v in vectors(4*i):
        norm = norm2(v)
        s = 0
        for j,w in enumerate(sorted(a+b for a,b in combinations(v,2))+[0]):
            low[j] = min(low[j],s)
            high[j] = max(high[j],norm-2*s)
            s += 4*w
    return low, high

def interp(a,b,index):
    """Sixteen times the interpolant at (a/4,b/4)."""
    i,p = divmod(a,4)
    j,q = divmod(b,4)
    return sum(r*s*tables(i+m)[index][j+n]
               for m,r in enumerate((4-p,p)) if r
               for n,s in enumerate((4-q,q)) if s)

def fast(a,b):
    r = a%4
    return interp(a,b,1)+16*(M(b)-2*r*(4-r))

def survivors(x,y,t):
    # t is the maximum admissible product of degree vectors before adding 6k.
    low = interp(x,y,0)
    for k in range(x+1):
        if low > 16*(t+6*k):
            continue
        f,g = x-k,y-k
        h4 = (x+y)**2-16*(t+6*k)
        if min(fast(f,g), fast(g,f)) >= 4*h4:
            yield k

@lru_cache(6)
def ranked(f,g):
    """A bound on squared distance from v to any degree vector of size g."""
    return sorted(((norm2(v)-2*linear(v,g)+M(g),v,norm2(v)) for v in vectors(f)),
                  reverse=True)

def directions(x,y,t,k):
    f,g = x-k,y-k
    h4 = (x+y)**2-16*(t+6*k)
    out = set()
    for high,r,r2 in ranked(f,g):
        if 4*high < h4:
            break
        for cap,p,p2 in ranked(g,f):
            if 4*cap < h4:
                break
            if 4*(r2+p2-2*sum(a*b for a,b in zip(r,reversed(p)))) < h4:
                continue
            q = tuple(a-b for a,b in zip(r,reversed(p)))
            if 4*(-linear(q,g)-linear([-z for z in q],f)) >= h4:
                out.add(q)
    return sorted(out)

def price(cost,n):
    assert 0 < n < 480
    a = sorted(u+v for u,v in combinations(cost,2))
    return (a[n//4]+a[(n-1)//4])//2

def certificate(q,x,y,t,k):
    """Each positive margin is an exact certificate. No convergence claim."""
    scale = 10_000
    dual = [(x+y)*scale//8]*16
    f,g = x-k,y-k
    for step in range(50):
        u = [2*d-a*scale for d,a in zip(dual,q)]
        v = [2*d+a*scale for d,a in zip(dual,q)]
        alpha,beta = price(u,f),price(v,g)
        degree = [0]*16
        cost = alpha*f+beta*g
        gaps = []
        for i,j in combinations(range(16),2):
            m = min(u[i]+u[j]-alpha,v[i]+v[j]-beta,0)
            cost += 4*m
            if m < 0:
                degree[i] += 4
                degree[j] += 4
            gaps.append((4*(dual[i]+dual[j])-m,i,j,int(m<0)))
        for s,(gap,i,j,used) in enumerate(sorted(gaps)[:k//4+1]):
            w = min(4,k-4*s)
            cost += gap*w
            degree[i] += w*(2-used)
            degree[j] += w*(2-used)
        margin = cost*scale-norm2(dual)-4*(t+6*k)*scale**2
        if margin > 0:
            return step+1,margin
        dual = [d+6*(m*scale-d)//(50+15*step) for d,m in zip(dual,degree)]
    raise AssertionError((x,y,t,k,q))

def special():
    # If cost <= 6786, bound each degree by testing its exact range.
    vs = [v[::-1] for v in vectors(210) if linear(v,221)<=6786]
    assert len(vs)==2 and all(linear(v,221)==6784 for v in vs)
    for v in vs:
        for i in range(16):
            a,b = [],[]
            for j,l in combinations(range(16),2):
                (a if i in (j,l) else b).extend([v[j]+v[l]]*4)
            a.sort()
            b.sort()
            good = [z for z in range(61) if sum(a[:z])+sum(b[:221-z])<=6786]
            assert good
            if i < 4:
                assert max(good)==0
            elif i == 4:
                assert max(good)<=5
            else:
                assert min(good)>=36 and max(good)<=44
    assert 4*(comb(16,2)-comb(12,2))==216>=210
    assert 2*36-44 > 6786-6784 and 5 < 7
    return vs

def witness():
    """Construct the full 248 by 282 rectangle. Use direct Euclidean products."""
    roots = []
    for i,j in combinations(range(16),2):
        for s in (-1,1):
            for t in (-1,1):
                v = [0]*16
                v[i],v[j] = s,t
                roots.append(tuple(v))
    assert len(set(roots)) == 480 and all(norm2(v)==2 for v in roots)
    columns = [v for v in roots if not any(v[12:])]
    rows = [v for v in roots if any(v[12:])]
    extra_rows = [v for v in columns if not any(v[5:])][:32]
    extra_columns = [v for v in rows if any(v[5:12])][:18]
    assert (len(rows),len(columns),len(extra_rows),len(extra_columns)) == (216,264,32,18)
    rows += extra_rows
    columns += extra_columns
    assert (len(set(rows)),len(set(columns))) == (248,282)
    blocks = [[0,0],[0,0]]
    for i,u in enumerate(rows):
        for j,v in enumerate(columns):
            if sum(a*b for a,b in zip(u,v)) == 0:
                blocks[i>=216][j>=264] += 1
    assert blocks == [[48576,18*146],[32*182,32*18]]
    edges = sum(map(sum,blocks))
    area = len(rows)*len(columns)
    assert area == 69936 and edges == 57604 and 175680-edges <= 118080
    return dict(rows=len(rows),columns=len(columns),area=area,edges=edges,blocks=blocks)

def check():
    rows = []
    sizes = 0
    for a in range(1,265):
        b = min(480,69935//a)
        if spectral(a,b) < 3360*57600:
            continue
        sizes += 1
        x,y = 480-b,480-a
        t = 175680-366*(x+y)+x*y-57600
        ks = list(survivors(x,y,t))
        if not ks:
            continue
        calls = []
        for k in ks:
            if (a,b,k)==(259,270,7):
                assert (x,y,t+6*k)==(210,221,6786)
                continue
            for q in directions(x,y,t,k):
                calls.append(certificate(q,x,y,t,k))
        rows.append(dict(a=a,b=b,overlap=ks,directions=len(calls),
                         max_steps=max((n for n,m in calls),default=0),
                         min_margin_scaled=min((m for n,m in calls),default=None)))
    assert sizes==76 and len(rows)==14
    # Appendix E, each row gives a, b, first k, last k and number of directions.
    table = [
        (230,304,13,13,0), (233,300,11,15,74), (236,296,12,17,28),
        (237,295,5,22,2428), (240,291,11,21,45), (241,290,5,24,1848),
        (245,285,12,16,18), (246,284,8,18,227), (247,283,4,21,6714),
        (255,274,13,14,0), (256,273,12,16,0), (257,272,10,18,78),
        (258,271,8,18,651), (259,270,7,19,976),
    ]
    for row,(a,b,lo,hi,count) in zip(rows,table,strict=True):
        assert (row['a'],row['b'],row['directions']) == (a,b,count)
        assert row['overlap'] == list(range(lo,hi+1))
    total = sum(row['directions'] for row in rows)
    steps = max(row['max_steps'] for row in rows)
    margin = min(row['min_margin_scaled'] for row in rows if row['directions'])
    assert (total,steps,margin) == (13087,28,960000)
    rectangle = witness()
    return dict(sizes_after_spectral=sizes,rows=rows,special=special(),
                directions=total,max_steps=steps,min_margin_scaled=margin,
                witness=rectangle,inverse_D=rectangle['area'])

if __name__ == "__main__":
    print(json.dumps(check(),indent=2))

