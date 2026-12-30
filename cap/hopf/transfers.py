"""Local complex dual transfers for the derivative around (Wbar,fbar)."""
from center import *
from flint import acb_mat as CM
ctx.prec=148
S=12800
dt=time0
@lru_cache(None)
def X(i):return dt(i).exp()
D=28
ctx.cap=D+4
def mesh():
    segments=[(-39,1600),(-7,800),(-5,480),(-3,240),(-2,160),(-1.25,80),(-.75,32),(-.45,80),(-.25,200),(.5,400),(1.5,800),(5,1600),(9,3200),(16,6400),(72,0)]
    return sum([list(range(round(A*S),round(B*S),h)) for (A,h),(B,_) in zip(segments,segments[1:])],[])+[round(segments[-1][0]*S)]
ed=mesh()
def cbig(r):return C(big(r),big(r))
def trunc(p):return p.truncate(D+1)+cbig(mag(p.right_shift(D+1)))
def ic(p):
    assert p(unit).real>0
    q=cmid(CP(CS(p.coeffs(),prec=D+1).inv().coeffs()))
    return q+cbig(mag(1-q*p)/p(unit).real.lower())
def integ(p):
    q=cmid(p);r=q.integral()
    return r(1)-r(-1)+cbig(2*mag(p-q))
leg=[Poly([1]),Poly([0,1]),Poly([-one/2,0,3*one/2])]
def loaded():
    global panels,mu,ze,fe,gerr,w0,slope,flead,ue,fn,zn
    z=read(Path('.'),'center')
    mu=C(R(z['mr']),R(z['mi'])); ze,fe,gerr,ue,fn,zn=map(R,[z['ze'],z['fe'],sharp['F'],z['ue'],z['fn'],z['zn']])
    W=prof()
    pp=read(Path('.'),'pair')
    panels=[[CP(p) for p in row]+[cpoly(p) for p in fzu] for row,fzu in zip(W,pp)]
    assert len(panels)+1==len(e)
    w0=W[0][0](-1)/X(e[0])
    flead=(2+(2-w0)*mu/a)/(1+mu+a/2)
    slope=((2-w0)/a-flead)/(1+mu+a/2)
    assert ab(slope)<1 and ab(flead)<2 and ab(mu)<R('.60') and mu.real>R('.58')
def approx(A,B):
    m,l=geom(B-A);x=CP([m,l])
    j=bisect_right(e,(A+B)//2)-1
    m0,h=geom(e[j+1]-e[j])
    z=(x*X(A-e[j])-m0)*(1/h)
    if A>=e[j] and B<=e[j+1]:return x,l,[trunc(p(z)) for p in panels[j][:5]]
    polys=[cmid(p.truncate(D+1)(z)) for p in panels[j][:5]]
    errors=zeros(5)
    for j in range(bisect_right(e,A)-1,bisect_left(e,B)):
        b=safe_max(A,e[j]);end=safe_min(B,e[j+1])
        assert b<end
        m0,h=geom(e[j+1]-e[j])
        y=CP(list(geom(end-b)))
        zz=(y*X(b-e[j])-m0)*(1/h)
        t=(y*X(b-A)-m)*(1/l)
        for i,p in enumerate(panels[j][:5]):
            errors[i]=safe_max(errors[i],mag(p(zz)-polys[i](t)))
    return x,l,[p+cbig(r) for p,r in zip(polys,errors)]
def base(A,B):
    x,l,(w,p,v,f,z)=approx(A,B)
    wo=omega(X(A))*X(B-A)
    T=trunc((1-mu/a)*(w+cbig(gerr*wo)))
    z+=cbig(ze);f+=cbig(fe*wo)
    vi=ic(v+cbig(ve));xi=ic(x);t=trunc(vi*xi)
    Cq=trunc(scale*p*vi*(1+cbig(pe)))
    # y, d=F-Ty, in coordinates (nu,K*h)
    wy=trunc(-a*t*t);wd=trunc((a*T-2*a*Cq+w)*t*t)
    by=trunc(-z*t);bd=trunc(((T-Cq)*z-f)*t)
    def propagator(lam):
        coef=t*(l*lam)
        pr=coef.integral()
        h=cmid(CP(CS((pr-pr(1)).coeffs(),prec=D+1).exp().coeffs()))
        hi=CP(CS(h.coeffs(),prec=D+1).inv().coeffs())
        def adj(r,endpoint=0):
            g=(r*hi).truncate(D+1).integral()
            q=cmid((h*(endpoint+g(1)-g)).truncate(D+1))
            return q+cbig(ab(q(1)-endpoint)+2*mag(q.derivative()+r-coef*q))
        return adj
    Y=propagator(mu);D0=propagator(mu+1)
    hy=Y(CP([0]),1);hd=D0(CP([0]),1)
    hm=[hy(-1),C(0)];dd=[C(0),hd(-1)]
    ww=[trunc(hy*wy),trunc(hd*wd)]
    bb=[trunc(hy*by),trunc(hd*bd)]
    for i,p0 in enumerate(leg):
        r=trunc(CP(p0)*(R(2*i+1)/2)*xi)
        jy=Y(trunc(r*T));jd=D0(r)
        hm.append(jy(-1));dd.append(jd(-1))
        ww.append(trunc(jy*wy+jd*wd))
        bb.append(trunc(jy*by+jd*bd))
    return x,l,hm,dd,ww,bb
if __name__=='__main__':
    loaded()
    print(len(ed),mu,slope,fe,ze)
    vr=zero
    for A,B in zip(ed,ed[1:]):
        x,l,hy,hd,ww,bb=base(A,B)
        err=safe_max(up((mag(w-cmid(w))+mag(b-cmid(b)))*l/(one if not i else omega(X(A)))) for i,(w,b) in enumerate(zip(ww,bb)))
        if err>vr:
            vr=err
            print(A/S,B/S,vr.str(7))
