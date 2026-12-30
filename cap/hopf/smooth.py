"""Exact polynomial projection errors after freezing D*h at cell midpoint."""
from projection import *

@lru_cache(None)
def peano(k):
    # monomial t^k minus its three Legendre moments
    if k<3:return Poly([0])
    if k%2:return Poly([0,-R(3)/(k+2)]+[zero]*(k-2)+[one])
    d=R(5)/2*(R(3)/(k+3)-one/(k+1))
    return Poly([d/2-one/(k+1),zero,-3*d/2]+[zero]*(k-3)+[one])
@lru_cache(None)
def pm(k):
    p=peano(k)
    q=(p*p).integral()
    # uniform: endpoints and critical points of t^k - a - b*t^m
    m=1 if k%2 else 2
    t=(-m*p[m]/k)**(one/(k-m))
    assert 0<t<1
    return high(ab(p(0)),ab(p(t)),ab(p(1))),up(((q(1)-q(-1))/2).sqrt())
def cost(p,err):
    su=5*err;rm=err
    for k0 in range(3,p.degree()+1):
        s,r=pm(k0)
        su+=ab(p[k0])*s;rm+=ab(p[k0])*r
    return up(su),up(rm)
def solver(rate,lo):
    # y_t = rate*y + src, specified on left
    assert lo>0
    pr=rate.integral()
    h=cmid(CP(CS((pr-pr(-1)).coeffs(),prec=D+1).exp().coeffs()))
    hi=CP(CS(h.coeffs(),prec=D+1).inv().coeffs())
    def solve(y0,src):
        q=(hi*src).truncate(D+1).integral()
        p=cmid((h*(q+y0-q(-1))).truncate(D+1))
        return p,up(ab(p(-1)-y0)+mag(p.derivative()-rate*p-src)*small(R(2),1/lo))
    return solve
def cell(A,B,Y,F,lead):
    mu=mo.mu
    x,l,(w,p,v,f,z)=approx(A,B)
    wref=omega(X(A))*X(B-A)
    z+=cbig(mo.ze);f+=cbig(mo.fe*wref)
    vi=ic(v+cbig(ve));xi=ic(x);s=trunc(l*xi);sx=trunc(xi*(1/X(A)))
    at=trunc(s*vi)
    cq=trunc(scale*p*(1+cbig(pe))*vi)
    r=trunc(-a*at*vi);t=trunc(at*(vi*(a/2)-z))
    k0=trunc((2*a*cq-w)*vi*at*sx)
    b=trunc(-mu*at);c1=trunc(-s-(1+mu)*at);psi=trunc((a-mu)*cq*at*sx)
    j=trunc(-(cq*z+f)*at*sx+k0*(one/2)+c1*lead)
    bmin=-b(unit).real.upper();cmin=-c1(unit).real.upper()
    sy=solver(b,bmin)
    sf=solver(c1,cmin)
    sup=rms=zero
    zh=small(cd*X(B),kap)
    for Y0,F0,ty,tf,scale0 in [(1,0,CP([0]),CP([0]),Y),(0,1,CP([0]),CP([0]),F),(0,0,t,j,lh),(0,0,r,-k0,zh)]:
        yp,ye=sy(Y0,ty)
        fp,err=sf(F0,tf+psi*yp)
        err=up(err+mag(psi)*ye*small(R(2),1/cmin))
        su,rm=cost(fp,err)
        sup+=scale0*su;rms+=scale0*rm
    m0,m1=osc(B-A)
    dz=small(supom*m0,X(B)*m1,2*zh)
    yr=mag(r)*small(R(2),1/bmin)*dz
    src=mag(k0)*dz+mag(psi)*yr
    fr=src*small(R(2),1/cmin)
    rough=src+mag(c1)*fr
    return [up(sup),up(rms),small(5*fr,rough*(R(12)/35).sqrt()),small(fr,rough*(one/18).sqrt())]
def run():
    loaded()
    mu=mo.mu
    L=X(ed[0])
    Y=up(10000*L);F=up(5000000*L)
    left=up(F*L/omega(L))
    vals=[]
    for i,(start,end) in enumerate(zip(ed,ed[1:])):
        h=dt(end-start);l=h.expm1()/2
        lead=mo.slope if start<-3*S else C(0)
        if start==-3*S:F=up(F+lh*ab(mo.slope))
        dr=5 if -2*S<=start<S else (32 if -6*S<=start<6*S else 160)
        cells=sorted(set([start,end]+list(range((start//dr+1)*dr,end,dr))+e[bisect_right(e,start):bisect_left(e,end)]))
        Y0=Y;F0=F
        for A,B in zip(cells,cells[1:]):
            d=dt(B-A)
            x,V,w,p,g,z=fields(A,B)
            q=a*p/V
            cq=q/a
            r=-a/V**2
            t=(a/(2*V)-z)/V
            k0=(2*q-w)/V**2
            psi=(a-mu)*cq/V
            c1=-1-(1+mu)/V
            j=-(cq*z+g)/V+k0/2+c1*lead
            # Cancellation at the left end is essential for the slow modes.
            bound=small(cd*x,kap)
            sy=up(ab(t)*lh+ab(r)*bound)
            yn=step(Y,sy,mu.real/V,d)
            yy=safe_max(Y,yn)
            sf=up(ab(psi)*yy+ab(j)*lh+ab(k0)*bound)
            fn=step(F,sf,1+(1+mu.real)/V,d)
            Y,F=yn,fn
        ratio=up(X(end)/safe_min(low(omega(X(start))),low(omega(X(end)))))
        vals.append(cell(start,end,Y0,F0,lead)+[ratio])
    xr=X(ed[-1]);om=omega(xr)
    # Stationary upper solutions on the right ray. Use the profile beta bound.
    assert c-kbeta*11*xr**(-be)>2 and c<R('2.1')
    assert mo.fn<18 and mo.zn+mo.ze<2
    uu=kbeta*xr**(-be)
    wtail=high(ab(w)*xr/om+mo.gerr, a*ab(p)*xr/om/2/(1-be*c))+mo.gerr
    ct=up(ab(p)*xr/om/2)
    ht=up((2*a*ct+wtail)/2)
    yt=high(Y,(a*uu/2+2*lh)/mu.real)
    gt=high(ab(g)*xr/om,(2*ab(a-mu)*ct+18*ht*uu)/(1+mu.real-be*c))
    rt=high(F*xr/om,(ab(a-mu)*ct*yt+lh*(ct*2+gt)+ht*uu)/(1+mu.real-be*c))
    print('tails',left,rt,wtail,ct,gt)
    save('smooth',dict(ed=ed,envs=vals,left=left,right=rt))
    for k0 in range(2):
        v=[up(t[2*k0]*t[4]) for t in vals]
        for l0,r0 in [(-39,-5),(-5,-2),(-2,-1.25),(-1.25,-.75),(-.75,-.45),(-.45,-.25),(-.25,.5),(.5,5),(5,16),(16,72)]:
            ids=[i for i,s in enumerate(ed[:-1]) if l0<=s/S<r0]
            i=safe_max(ids,key=lambda i:v[i])
            print(k0,l0,ed[i]/S,float(v[i]))
if __name__=='__main__':run()
