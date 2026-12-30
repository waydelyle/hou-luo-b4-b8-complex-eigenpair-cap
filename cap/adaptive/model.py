"""Whole-line center interface and Volterra projection onto X P_0..X P_2."""
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parents[1]))
from constants import *
from functools import lru_cache
from flint import arb_series as Series
import sys,os,math
lab=Path(__file__).resolve().parents[3]
seed=Path.cwd()
branch=seed.name
assert branch in ['b'+str(i) for i in range(3,9)]
from bisect import bisect_right,bisect_left
unit=R(0,1)
def mag(p):return p(unit).abs_upper()
def up(x):return x.upper()
def ab(x):return x.abs_upper()
def big(x):return R(0,x)
def lower(x):return x.lower()
def integ(p):
    a=mid(p).integral()
    return a(1)-a(-1)+big(2*mag(p-mid(p)))
def tail(p):
    a=mid(p).integral()
    return a(1)-a+big(2*mag(p-mid(p)))
D=24
ctx.cap=D+3
def trunc(p):return p.truncate(D+1)+big(mag(p.right_shift(D+1)))
def invpoly(p):
    lo=p(unit).lower()
    assert lo>0
    a=Poly(Series(p.coeffs(),prec=D+1).inv().coeffs())
    return a+big(mag(1-a*p)/lo)
def mid(p):return Poly([x.mid() for x in p.coeffs()])
def zeros(n): return [zero]*n
def maxabs(x):return safe_max(map(ab,x))
def absM(T):return Mat(T.nrows(),T.ncols(),[ab(x) for x in T])
def normrow(row):return up(sum(map(ab,row)))
def rownorm(T):return [normrow(r) for r in T.tolist()]
S=12800
rate=80
cell=S//rate
assert cell*rate==S
L=-100;U=416
def dt(i):return R(int(i))/S
@lru_cache(None)
def X(i):return dt(i).exp()
step=one/rate
q=step.exp()
h=(q-1)/2
m=1+h
arg=Poly([m/h,1])
def mesh():
    # mesh nodes in units of 1/12800 in s, widths H in units of 4/12800
    segments=[(-34,640),(-9,320),(-5,160),(-3.5,80),(-2.5,40),(-1.3,20),(-.75,10),(-.5,20),(-.3,40),(.3,80),(1.5,160),(8,240),(14,400),(21,640),(32,1280),(100,0)]
    if branch in ['b6','b7','b8']:
        segments=[(-34,520),(-9,320),(-5,160),(-3.5,80),(-2.5,40),(-1.3,20),(-.75,8),(-.5,16),(-.3,40),(.3,80),(1.5,160),(8,240),(14,400),(21,640),(32,1280),(104,0)]
    if branch in ['b7','b8']:
        segments=[(-35,480),(-9,240),(-6,120),(-4,64),(-2.5,32),(-1.25,16),(-.75,8),(-.45,16),(-.30,32),(.375,64),(1.5,120),(6,192),(10,320),(18,480),(32,1280),(110,0)]
    if branch=='b8':
        segments=[(-35,480),(-9,240),(-6,120),(-4,64),(-2.5,32),(-1.25,16),(-.75,8),(-.625,4),(-.5,8),(-.45,16),(-.30,32),(.375,64),(1.5,96),(6,160),(10,220),(15,360),(21,560),(32,1120),(110,0)]
    ed=[]
    for (a,H),(b,_) in zip(segments,segments[1:]):
        ed.extend(range(round(a*S),round(b*S),4*H))
    ed.append(round(segments[-1][0]*S))
    return ed
def read():
    global doc,c,lam,ve,pe,fe,scale,panels,wn
    doc=load(seed/'center.json')
    assert (doc['L'],doc['U'],doc['unit'],doc['degree'])==(L,U,S,38) and branch=='b'+str(doc['branch'])
    global edges
    edges=doc['edges']
    c=R(doc['c']);lam=c-2
    ve,pe,fe,scale,wn=[R(doc[k]) for k in ['V_error','p_error','interior','Pscale','Wnorm']]
    panels=[[Poly([R(x) for x in p]) for p in row] for row in load(seed/'panels.json')]
    assert len(panels)+1==len(edges)
    assert wn<20 and R(doc['Vmin'])>R('.015') and 2<c<R('2.3')
def polynomials(A,B):
    # single polynomial validated by restriction to all intersected center cells
    l=(X(B-A)-1)/2
    x=Poly([1+l,l])
    j=bisect_right(edges,(A+B)//2)-1
    a0=edges[j]
    h=(X(edges[j+1]-a0)-1)/2
    z=(x*X(A-a0)-1-h)*(1/h)
    if A>=a0 and B<=edges[j+1]:return x,l,[trunc(p(z)) for p in panels[j]]
    polys=[mid(p.truncate(D+1)(z)) for p in panels[j]]
    errors=zeros(3)
    for a in range(bisect_right(edges,A)-1,bisect_left(edges,B)):
        b=safe_max(A,edges[a]);e=safe_min(B,edges[a+1])
        assert b<e
        h=(X(edges[a+1]-edges[a])-1)/2
        rx=(X(e-b)-1)/2
        y=Poly([1+rx,rx])
        zz=(y*X(b-edges[a])-1-h)*(1/h)
        t=(y*X(b-A)-1-l)*(1/l)
        for i,p in enumerate(panels[a]):
            errors[i]=safe_max(errors[i],mag(p(zz)-polys[i](t)))
    return x,l,[p+big(r) for p,r in zip(polys,errors)]
leg=[Poly([1]),Poly([0,1]),Poly([-one/2,0,3*one/2])]
def base(A,B):
    x,l,(w,p,v)=polynomials(A,B)
    wref=omega(X(A))
    g=w+big(fe*wref*X(B-A))
    v+=big(ve)
    vi=invpoly(v);xi=invpoly(x)
    t=trunc(vi*xi)
    Q=trunc(lam*scale*p*vi)+big(lam*scale*mag(p)*mag(vi)*pe.expm1())
    pr=t.integral()*l
    H=Poly(Series((pr-pr(1)).coeffs(),prec=D+1).exp().coeffs())
    H=mid(H)
    H+=big(mag(H.derivative()-H*t*l)*2+abs(H(1)-1))
    assert H(-1)>0
    w1=trunc(-lam*t*t)
    w2=trunc(((1+lam)*g-2*Q)*t*t)
    b1=t
    b2=trunc((Q*(1/lam)-g)*t)
    # Propagate m,d and 3 output moments.
    Hm=[one,zero]; Hd=[zero,H(-1)]
    for i,p0 in enumerate(leg):
        r=trunc((R(2*i+1)/2)*p0*xi)
        jm=trunc(tail(trunc(r*g)))
        # Jd' = -r + l*t*Jd, Jd(1)=0. Integrate backward.
        # candidate uses H and an approximate inverse (formal series only).
        hi=Poly(Series(mid(H).coeffs(),prec=D+1).inv().coeffs())
        jd=mid((H*tail((r*hi).truncate(D+1))).truncate(D+1))
        jd+=big(ab(jd(1))+2*mag(jd.derivative()+r-jd*t*l))
        Hm.append(jm(-1));Hd.append(jd(-1))
        if not i:
            ww=[w1,trunc(H*w2)]
            bb=[b1,trunc(H*b2)]
        ww.append(trunc(jm*w1+jd*w2))
        bb.append(trunc(jm*b1+jd*b2))
    return x,l,Hm,Hd,ww,bb
if __name__=='__main__':
    ed=mesh();print('M',len(ed)-1, 'N',3*len(ed)-2)
    read();start=time.monotonic()
    err=zero
    for A,B in zip(ed,ed[1:]):
        x,l,Hm,Hd,ww,bb=base(A,B)
        wref=omega(X(A))
        cost=safe_max((mag(w-mid(w))+mag(b-mid(b)))*l/(one if not i else wref) for i,(w,b) in enumerate(zip(ww,bb)))
        if cost.upper()>err:
            err=cost.upper();print(A/S,B/S,err.str(5),flush=True)
    print('time',time.monotonic()-start)
