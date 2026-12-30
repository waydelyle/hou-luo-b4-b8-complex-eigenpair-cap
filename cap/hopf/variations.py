"""Global profile perturbation and second derivative bounds, including both rays."""
from projection import *
rw=R('6.8755e-27')
rf=R('1e-12')
def estimates():
    loaded()
    mu=mo.mu
    mm=mu.real-lh*rf;M=ab(mu)+lh*rf;N=ab(mu+1)+lh*rf;J=ab(a-mu)+lh*(rf+rw)
    assert mm>R('.58') and M<R('.60') and J<R('.51')
    assert lh<3 and ah<4 and cd<1 and kap<2 and mo.fn<18 and R(doc['Wnorm'])<11
    aa=a+lh*rw; assert aa<R('.091')
    # Each record bounds V from below and |u|, C/omega, H/omega,
    # |D_W C|/omega, |D_W H|/omega, |D_W(a/V)|, |K*h| from above.
    x0=X(e[0]); xr=X(e[-1])
    m=up(20000*x0)
    assert (lh*12+aa)/R('.044')**2<20000
    assert (a-lh*rw)/2-12*x0>R('.044') and 2*c<5
    assert (2*12*x0/R('.044')).exp()*x0/omega(x0)<R('1.001')
    rows=[]
    def add(v,u,t,w,dt,dm,k0):
        h=(2*aa*t+w)/v
        dh=(2*(lh*t+aa*dt)+1+ah*h)/v
        rows.append([v.lower()]+list(map(up,(u,t,h,dt,dh,dm,k0))))
    vl=R('.044');t=R('1.001')/vl
    add(vl,one,t,R(3),t*(m+ah/vl),m,kap)
    assert 2>ab(mo.w0) and M/2+19*cd*x0<1
    for A,B,(w,p,v,f,z,u) in zip(e,e[1:],mo.panels):
        x=X(B);om=safe_min(low(omega(X(A))),low(omega(x)))
        vb=v(unit).real+big(ve+rw*ah);lo=vb.lower()
        assert lo>R('.018') and vb<R('2.1')
        dm=small((lh*(ab(v(unit).real-a/2)+ve+rw*cd*x)+aa*cd*x)/lo**2,lh/lo+aa*ah/lo**2)
        m=up(m+dt(B-A)*dm)
        t=up(mag(p)*scale*(1+pe)*(rw*m).exp()/(om*lo))
        kv=small(kap,kbeta*R(2)**(-1-be)*X(A)**(-be))
        add(lo,mag(u)+mo.ue+kv*rf,t,mag(w)/om+rw,t*(m+ah/lo),dm,kv)
    # At the last node P/omega is nonincreasing on every ball ray.
    assert c-lh*rw-12*kbeta*xr**(-be)>2 and c+ah*rw<R('2.1')
    assert lh/2+aa*ah/4<2 and aa/2-1+be<-R('.6') and 1/(R('.6')*one.exp())<1
    t=up(mag(p)*scale*(1+pe)*(rw*m).exp()/(omega(xr)*2))
    kv=kbeta*xr**(-be)
    add(R(2),19*kv,t,rw,t*(m+ah/2+2),R(2),kv)
    # Global scalar barriers are valid on every characteristic from -infinity.
    d=1+mm-be*R('2.1')
    assert d>1
    def sup(fun):return safe_max(up(fun(*row)) for row in rows)
    # Variables in omega units for G and its derivatives, absolute for z.
    z=sup(lambda v,u,t,h,tc,hc,dm,k: aa*u/v/mm)
    g=sup(lambda v,u,t,h,tc,hc,dm,k: (J*t*z+h*u)/d)
    y=sup(lambda v,u,t,h,tc,hc,dm,k: (aa*k/v+lh*z)/mm)
    f=sup(lambda v,u,t,h,tc,hc,dm,k: (J*t*y+lh*(t*z+g)+h*k)/d)
    yy=2*lh*y/mm
    ff=sup(lambda v,u,t,h,tc,hc,dm,k: (J*t*yy+2*lh*(t*y+f))/d)
    zw=sup(lambda v,u,t,h,tc,hc,dm,k: (dm*u+ah*(aa*u/v+M*z)/v)/mm)
    gw=sup(lambda v,u,t,h,tc,hc,dm,k: ((lh*t+J*tc)*z+J*t*zw+hc*u+ah*(J*t*z+h*u+N*g)/v)/d)
    yw=sup(lambda v,u,t,h,tc,hc,dm,k: (dm*k+lh*zw+ah*(aa*k/v+lh*z+M*y)/v)/mm)
    fw=sup(lambda v,u,t,h,tc,hc,dm,k: ((lh*t+J*tc)*y+J*t*yw+lh*(tc*z+t*zw+gw)+hc*k+ah*(J*t*y+lh*(t*z+g)+h*k+N*f)/v)/d)
    out=dict(rw=rw,rf=rf,z=z,g=g,y=y,f=f,yy=yy,ff=ff,zw=zw,gw=gw,yw=yw,fw=fw,m=m,
        minima=[mm,d,safe_min(row[0] for row in rows)],maxima=[safe_max(v) for v in zip(*rows)])
    print(show(out)); save('variations',out)
if __name__=='__main__':estimates()
