"""Paper II. Exact finite witnesses and enumeration, Python 3.10+.
Use: python -I -B -S -X utf8 check_graphs.py
The payload contains both full F tables, interpolation quadratics and spectra.
The separate phase-shift regression uses floating point.
"""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, isqrt
from collections import Counter
import json
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def graph(x):
    rows=[]
    for i in range(16):
        a,b=divmod(i,4)
        r=0
        for j in range(16):
            c,d=divmod(j,4)
            dx,dy=(a-c)%4,(b-d)%4
            old=(dx==0 or dy==0) if x=="R" else (dx,dy) in (
                (0,1),(0,3),(1,0),(3,0),(1,1),(3,3))
            r|=int(i!=j and not old)<<j
        rows.append(r)
    assert rows[0]==(0xEEE0 if x=="R" else 0x6FC4)
    for i,j in product(range(16),repeat=2):
        a=rows[i]>>j&1
        assert a==rows[j]>>i&1
        assert (rows[i]&rows[j]).bit_count()==6+3*int(i==j)-2*a
    return rows

def table(rows):
    # Independent of the histogram recursion in the paper. All masks, sorted degrees.
    A=[[0]*17 for _ in range(17)]
    for mask in range(1<<16):
        i=mask.bit_count()
        v=0
        for j,w in enumerate(sorted(((row&mask).bit_count() for row in rows),reverse=True),1):
            v+=w
            A[i][j]=max(A[i][j],v)
    for i,j in product(range(17),repeat=2):
        assert A[i][j]==A[j][i]==9*(i+j-16)+A[16-i][16-j]
    return A

def value(rows,U,V):
    return sum((rows[u]>>v)&1 for u in U for v in V)

def curve(A):
    C=[0]*257
    for i,j in product(range(17),repeat=2):
        C[i*j]=max(C[i*j],A[i][j])
    for b in range(1,257):
        C[b]=max(C[b],C[b-1])
        assert 2*C[b]>b
    assert C[255]<144==C[256]
    return C

def interp(X,A):
    out=[]; vals={}
    groups=[(2,(10,11)),(2,(12,)),(2,(13,14,15)),(3,(8,)),(3,(9,)),(3,(10,)),(4,(6,)),(4,(7,))]
    for i,j in product(range(2,6),range(5,16)):
        l=max(F(i),F(32,j+1)); r=min(F(i+1),F(32,j))
        if l>=r: continue
        d=A[i+1][j+1]-A[i+1][j]-A[i][j+1]+A[i][j]
        b=A[i+1][j]-A[i][j]-d*j
        c=A[i][j+1]-A[i][j]-d*i
        a=A[i][j]-b*i-c*j-d*i*j
        for p,q in product([i,i+1],[j,j+1]):
            assert A[p][q]==a+b*p+c*q+d*p*q
        a+=32*d; c*=32
        item=dict(i=i,j=j,l=l,r=r,coeff=[a,b,c])
        if i==5:
            assert (a,b,c)==(48,-2,-64)
        else:
            T=F(177,7) if X=="R" else F(26)
            P=lambda x:-b*x*x+(T-a)*x-c
            points=[l,r]
            if b<0:
                v=(T-a)/(2*b)
                if l<v<r: points.append(v)
            vals[i,j]=min(map(P,points))
            assert vals[i,j]>=0
            item.update(minimum=vals[i,j], points=points)
        out.append(item)
    assert len(out)==13
    assert (48-F(177,7))**2>512 and (48-26)**2<512
    floors=[int(100*min(vals[i,j] for j in js)) for i,js in groups]
    assert floors==([285,342,770,114,283,281,0,0] if X=='R' else [400,711,946,0,237,256,326,0])
    return dict(intervals=out, minimum_floor_times_100=floors)

def join(A,n):
    p=n-16; ds=n-7; target=12*n-110
    assert 2*(n-1)*(n*(n-1)-96)>=n**3
    assert 4*(13*ds-target)>169 and 2*n*ds-n*n>target
    # All sizes which can meet the target. Optimize old and new labels separately.
    best=[n*n]*(target+1)
    for a in range(13):
        for b in range(13-a):
            area=(n-a)*(n-b)
            for c,e in product(range(a+1),range(b+1)):
                i=a-c; j=b-e
                xy=A[i][j]+c*j+e*i+c*e-max(0,c+e-p)
                loss=ds*(a+b)+6*(c+e)-xy
                assert loss>=0
                if loss<=target: best[loss]=min(best[loss],area)
    for d in range(1,len(best)): best[d]=min(best[d],best[d-1])
    return best

def retained(A,n):
    # Enumerate the retained rectangle independently. No cutoff on the
    # number of deletions, no appeal to the proof's concavity reduction.
    p=n-16; total=n*(n-1)-96; stop=12*n-110
    best=[n*n]*(stop+1)
    for i,j in product(range(17),repeat=2):
        for c,e in product(range(p+1),repeat=2):
            # Minimum number of vertices common to both new subsets.
            hits=A[i][j]+i*e+c*j+c*e-max(0,c+e-p)
            loss=total-hits
            assert loss>=0
            if loss<=stop:
                best[loss]=min(best[loss],(i+c)*(j+e))
    for loss in range(1,stop+1):
        best[loss]=min(best[loss],best[loss-1])
    return best

def phase_test():
    # Floating regression for Proposition 6.2 using the actual nine phases.
    # On each two-spinor block take the Dirac matrix [[0,f],[f,0]].
    from cmath import exp
    from math import sqrt,pi,cos,sin
    w={0:1.0}
    for f,k in ((sqrt(2),1),(sqrt(6),2),(sqrt(8),1)):
        b=cos(pi*k*f)
        assert b<0
        z=Counter()
        for j,c in w.items():
            for t,d in ((0,-b/(1-b)),(k,0.5/(1-b)),(-k,0.5/(1-b))):
                z[j+t]+=c*d
        w=z
    assert set(w)==set(range(-4,5)) and abs(sum(w.values())-1)<1e-14
    trials=0
    for h,tau in [(0.001,0.0),(0.005,0.012),(0.025,0.025)]:
        y={j:pi*j+h*((j+4)**2/32-1) for j in w}
        a=w.copy()
        a[0]-=tau/2
        a[1]+=tau/2
        rho=tau+sqrt(8)*h
        assert min(a.values())>=0 and abs(sum(a.values())-1)<1e-14 and rho<=0.1
        assert abs(sum(abs(a[j]-w[j]) for j in w)-tau)<1e-14
        for f in (sqrt(2),2,sqrt(6),sqrt(8)):
            ideal=sum(c*exp(1j*pi*j*f) for j,c in w.items())
            plus,minus=(sum(a[j]*exp(1j*y[j]*t) for j in a) for t in (f,-f))
            assert abs(ideal-int(f==2))<1e-14
            assert abs(plus-minus.conjugate())<1e-14
            if f==2:assert abs(plus-minus)>1e-6
            u=sum(a[j]*cos(y[j]*f) for j in a)
            v=sum(a[j]*sin(y[j]*f) for j in a)
            readout=(2*u*u+2*v*v)/2
            assert abs(readout-(abs(plus)**2+abs(minus)**2)/2)<1e-14
            assert abs(readout-int(f==2))<=rho*rho+1e-14
            trials+=1
    return trials

def projector(rows,t):
    n=16*t
    P=[[rows[i//t]>>(j//t)&1 for j in range(n)] for i in range(n)]
    counts=Counter()
    for i,j in product(range(n),repeat=2):
        z=P[i][j]; b=int(i//t==j//t); diag=int(i==j)
        counts[diag,b,z]+=1
        def numer(h,j):
            y=P[h][j]; c=int(h//t==j//t)
            return (1,4*y+12*c-3,4*c-4*y+2,n*int(h==j)-16*c)
        E=numer(i,j)
        assert sum(E)==n*diag
        assert sum(a*v for a,v in zip((9,1,-3,0),E))==16*z
        imgs=[numer(h,j) for h in range(n) if P[i][h]]
        for l,lam in enumerate([9*t,t,-3*t,0]):
            assert sum(arr[l] for arr in imgs)==lam*E[l]
    assert counts==Counter({(1,1,0):16*t,(0,1,0):16*t*(t-1),
                            (0,0,1):144*t*t,(0,0,0):96*t*t})
    return sorted(counts.values())

def run_graph():
    g,h=graph('R'),graph('S')
    A,B=table(g),table(h)
    C,D=curve(A),curve(B)
    diff=[[i,C[i],D[i]] for i in range(1,257) if C[i]!=D[i]]
    assert diff==[[27,21,22],[32,25,26],[33,25,26],[34,25,26],
                  [44,33,32],[96,61,62],[97,61,62],[98,61,62]]
    assert [next(i for i,c in enumerate(L) if c>=26) for L in (C,D)]==[35,32]
    assert [value(g,[r],[4,7,9,10,11,13,14,15]) for r in [0,1,2,4]]==[7,6,6,6]
    assert [value(h,[r],[2,7,8,10,11,13,14,15]) for r in [0,1,4,5]]==[7,6,6,7]
    assert value(h,[0,1,4,5],[2,7,8,10,11,13,14,15])==26
    U,V=set(range(6)),{8,9,10,11,14,15}
    assert [value(g,u,v) for u,v in product((U,U-{2}),(V,V-{8}))]==[28,24,24,21]
    for i,j in product(range(12),repeat=2):
        if i+j<=11: assert A[i][j]==B[i][j]
    assert [A[i][12-i] for i in range(7)]==[0,9,16,21,25,27,28]
    assert [B[i][12-i] for i in range(7)]==[0,9,16,22,26,27,28]
    sizes=list(range(35,121))+[200,500,1000,10000]
    sample={}
    for n in sizes:
        a,b=join(A,n),join(B,n)
        assert a[:-1]==b[:-1] and a[0]==b[0]==n*n
        assert (a[-1],b[-1])==(n*n-12*n+35,n*n-12*n+32)
        if n in (35,40,100,10000):sample[n]=[len(a)-1,a[-1],b[-1]]
    boundary={}
    for n in range(33,41):
        a,b=retained(A,n),retained(B,n)
        assert a==join(A,n) and b==join(B,n)
        assert a[:-1]==b[:-1]
        boundary[n]=[len(a)-1,a[-1],b[-1]]
    assert boundary[33]==[286,726,725]
    assert boundary[34]==[298,782,780]
    assert boundary[35]==[310,840,837]
    def coeff(y):
        return 26*int(y%27==0)+sum(w*(int((y-k)%27==0)+int((y+k)%27==0))
                                      for k,w in ((13,9),(1,-3),(5,1)))
    assert [coeff(j) for j in (0,1,4,5,13)]==[26,-3,0,1,9]
    counts=[projector(g,t) for t in (1,2,3)]
    assert counts==[projector(h,t) for t in (1,2,3)]
    return dict(F_R=A,F_S=B, curves=[C,D], different_entries=diff,
              R=interp('R',A),S=interp('S',B),join_sizes=len(sizes),join_values=sample,
              projector_counts=counts, full_size_boundary=boundary,
              asymmetric_phase_checks=phase_test())

def roots(kind):
    out=[]
    def vec(w,start=0):
        return tuple([0]*start+list(w)+[0]*(16-start-len(w)))
    for start,width in ([(0,16)] if kind=='D' else [(0,8),(8,8)]):
        for a,b in combinations(range(width),2):
            for u,v in product([-2,2],repeat=2):
                w=[0]*width; w[a]=u;w[b]=v
                out.append(vec(w,start))
        if width==8:
            out.extend(vec(w,start) for w in product([-1,1],repeat=8) if sum(w)%4==0)
    assert len(out)==len(set(out))==480
    return out

def torus(kind):
    U=roots(kind)
    supports=[{i for i,y in enumerate(v) if y} for v in U]
    Y=[]
    hist={-8:1,-4:56,0:366,4:56,8:1}
    for i,v in enumerate(U):
        s=[sum(x*y for x,y in zip(v,w)) for w in U]
        assert Counter(s)==hist
        row=[int(t==0) for t in s]
        Y.append(row)
        for j,t in enumerate(s):
            diff=-4+t//2
            assert (diff%8==4)==(t==0)
            if kind=='D':
                a,b=supports[i],supports[j]
                assert row[j]==1-len(a&b)+2*int(a==b)-int(abs(t)==8)
    assert sum(map(sum,Y))==175680
    if kind=='E':
        assert sum(sum(row[240:]) for row in Y[:240])==57600
    else:
        assert all(sum(i in u and j in u for u in supports)==56*int(i==j)+4
                   for i,j in product(range(16),repeat=2))
        A=[i for i,v in enumerate(supports) if max(v)<12]
        deg=sorted((sum(Y[i][j] for i in A) for j in range(480)),reverse=True)
        assert len(A)==264 and Counter(deg)=={264:24,220:192,182:264}
        assert sum(deg[:218])==48940 and len(A)*218<=57600
        assert sum(deg[:266])==57676 and len(A)*266==70224
        upper=lambda z:F(316,480)*z*z+50*z
        assert upper(240)==49920 and upper(260)==F(172510,3)<57600
        assert F(57600-49920,175680)==F(8,183)
        assert F(118080,175680)==F(41,61)
        # Squared comparisons establish the open half-period conditions exactly.
        for a,k,lo,hi in [(2,1,1,3),(6,2,9,11),(8,1,5,7)]:
            assert lo**2<4*k*k*a<hi**2
    return dict(ordered_pairs=480**2,inner_product_histogram=hist,
                edges=175680, first_budget=57600, preliminary_spectral_loss_bounds=([118080]*2 if kind=="E"
                else [175680-int(upper(240)),175680-sum(deg[:218])]))
if __name__=="__main__":
    print(json.dumps(dict(graph=run_graph(),E=torus("E"),D=torus("D")),indent=2,default=str))
