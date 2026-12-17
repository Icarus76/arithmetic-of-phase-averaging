"""Integer certificates for The cost of successive rounding. Requires Python 3.10+."""
import json,sys
if not __debug__: raise SystemExit("Do not disable assertions")
def emit(data): print(json.dumps(data, indent=2, ensure_ascii=True, default=str))
from fractions import Fraction as Q
from math import comb

def upward(v):
    return -(-v.numerator//v.denominator)

def enclosure(v,places=12):
    rem=10**places
    a=v*rem
    def show(n):
        sign='-' if n<0 else ''
        return sign+str(abs(n)//rem)+'.'+str(abs(n)%rem).zfill(places)
    return [show(a.numerator//a.denominator),show(upward(a))]

def push(H,x,y,d):
    while len(H)>=2:
        a,b,_=H[-2];c,f,_=H[-1]
        if (f-b)*(x-c)>(y-f)*(c-a): break
        H.pop()
    H.append((x,y,d))

def evaluate(H,B):
    if B>=H[-1][0]:
        x,y,d=H[-1]
        return d,d,Q(y)
    i=next(i for i,q in enumerate(H) if q[0]>B)
    x,y,d=H[i-1];u,v,k=H[i]
    return d,k,y+(B-x)*Q(v-y,u-x)

def explore(h):
    A=1<<h;R=[];P=[];N=0;first=0;second=0;c=1;energy=0
    last=None;cut=None;unitseg=None
    for i in range(h+1):
        # moments by a sum over j < i; c = binom(h,i)
        deficit=i*N-first
        energy=(i*i*N-2*i*first+second)
        if i:
            assert energy-last[0]==N+2*last[2]
        z=(2*deficit+A)//(2*A)
        risk=energy-2*z*deficit+z*z*A
        loss=i*i*A-2*i*deficit+2*z*deficit-z*z*A
        if 2*deficit<=A: cut=(i,energy,loss)
        if loss<0 or risk<0 or risk>energy: raise ValueError
        if last is not None and last[0]<=A<energy:
            unitseg=(i-1,*last[:2],energy,loss)
        push(R,risk,loss,i)
        push(P,energy,loss,i)
        last=energy,loss,deficit
        N+=c;first+=i*c;second+=i*i*c
        c=c*(h-i)//(i+1)
    assert N==A and first==A*h//2 and second==A*(h*h+h)//4
    assert R[-1]==(A*(h+(h%2))//4,A*(h*h//4),h)
    assert P[-1]==(A*(h*h+h)//4,A*(h*h//4),h)
    sat=False
    if unitseg:
        d,b,u,b2,u2=unitseg
        sat=cut[0]>=d+1 and (u2-u)*(cut[1]-b)>=(A*(h*h//4)-u)*(b2-b)
    final_common=max(i for x,y,i in R if i<=cut[0])
    # Include a common point that lies on an edge but was removed for collinearity.
    if evaluate(R,Q(cut[1]))[-1]==cut[2]:final_common=cut[0]
    assert final_common>=cut[0]-1
    for i in range(final_common+1):
        assert R[i][2]==i or i==final_common
    left=next((x for x,y,i in R if i==final_common),cut[1])
    rows=[]
    for n,B in [('unit',Q(A)),('one_eighth',Q(A*h,8)),('one_quarter',Q(A*h,4)),('exp',Q(A>>((h+3)//4))),('edge',Q(2*h*h))]:
        i,j,r=evaluate(R,B)
        k,l,e=evaluate(P,B)
        assert 0<=e<=r<=A*(h*h//4)
        if n=='unit':
            if h==6:assert r/A==Q(311,40) and e/A==Q(1771,272)
            if sat:assert r==e
            equal=r==e
        rows.append(dict(budget=n,risk_caps=[i,j],positive_caps=[k,l],risk_loss=enclosure(r/A),
                         positive_loss=enclosure(e/A),equal=e==r))
    return dict(h=h,final_common=final_common,common_budget=enclosure(Q(left,A)),common_at_least_one=left>=A,vertices=[len(R),len(P)],largest_cut=cut[0],unit_certificate=sat,unit_equal=equal,items=rows)

def unit_test(h):
    # D is the final cut with mean deficit <= 1/2.
    A=1<<h; n=first=second=0; c=1
    from collections import deque
    last=deque(maxlen=3)
    for i in range(h+1):
        mean=i*n-first
        energy=i*i*n-2*i*first+second
        if 2*mean>A:
            D=i-1
            if D>=2:
                (b,u),(b2,u2),_=last
                strong=(u2-u)>=(h+1)*(b2-b)
                if strong and b2>=A:
                    return D,True,True
            r=explore(h)
            assert r['largest_cut']==D and r['final_common']>=D-1
            assert r['common_at_least_one']==r['unit_equal']
            return D,False,r['unit_equal']
        last.append((energy,i*i*A-2*i*mean))
        n+=c;first+=i*c;second+=i*i*c
        c=c*(h-i)//(i+1)
    raise ValueError(h)

def main():
    rows=[explore(h) for h in [*range(2,129),160,192,224,256,320,384,448,512,768,1024,2048,4096,8192]]


    tests=[unit_test(h) for h in range(2,4096)]
    missing=[h for h,(_,cert,ok) in enumerate(tests,2) if not ok]
    fallback=[h for h,(_,cert,ok) in enumerate(tests,2) if not cert]
    assert [h for h,(_,cert,ok) in enumerate(tests,2) if h>=52 and not ok]==[]
    assert max(missing)==51
    assert all(tests[r['h']-2][2]==r['unit_equal'] for r in rows if r['h']<4096)

    assert len(fallback)==78 and max(fallback)==101
    assert missing==list(range(2,25))+[26,28,29,30,31,33,35,40,42,51]
    emit(dict(unit_check=dict(first_h=2,last_h=4095,largest_cut=[t[0] for t in tests],
             full_hull_required=fallback,unequal=missing),description='Upper concave hull via exact integer moments. Inclusive decimal enclosures. End caps are from a chosen hull edge.',
             budgets=dict(unit='1',one_eighth='h/8',one_quarter='h/4',exp='2**(-ceil(h/4))',edge='2*h**2/2**h'),rows=rows))

if __name__=='__main__':main()
