"""Whole-line ODE comparison for the adaptive center."""
from precise import *
import precise
from pathlib import Path
def verify(j,e,panels,c,tailV,error):
    x0=time0(e[0]).exp();xu=time0(e[-1]).exp()
    w0,p0,v0=[p(-1) for p in panels[0]]
    scale=x0/p0;lam=c-2
    ratio=(-2*time0(cut)).exp()
    assert 0<ratio<1 and c>2 and w0>0 and p0>0
    geom_err=k*ratio**(terms+1)/(1-ratio)*(c+2)/(2*k)+w0*k*R(2).log()
    assert all(geom(b-a)[1]<R('.07') for a,b in zip(e,e[1:]))
    # Deliberately charge the elementary DCT-I bound 2M, without a sharp Lebesgue estimate.
    leb=2*order
    ve=up(leb*R('1.14')*(error+geom_err)+(1+leb)*tailV)
    assert ve>0 and ve<R('1e-12')
    wn=up(w0/omega(x0)); vm=one
    work=[]
    for i,(a,b,(w,p,v)) in enumerate(zip(e,e[1:],panels)):
        m,h=geom(b-a)
        u=time0(a).exp();om=safe_min(lower(omega(u)),lower(omega(time0(b).exp())))
        if b==e[-1]:
            assert w(-1)>0 and w(1).contains(0)
        else:assert w(unit)>0
        assert p(unit)>0 and om>0
        vt=v(unit)+big(ve)
        assert vt>0 and 1-be*vt>0
        vm=safe_min(vm,lower(vt))
        wn=safe_max(wn,up(mag(w)/om))
        op=Poly([m/h,1])
        ps=p.derivative()*op
        ws=w.derivative()*op
        ep=up((mag((lam-v)*p-v*ps)+ve*mag(p+ps))/(vt.lower()*p(unit).lower()))
        ew=up((mag(v*(w+v*ws)-lam*scale*p)+ve*(mag(w)+(2*mag(v)+ve)*mag(ws)))/(om*vt.lower()))
        work.append((ep,ew,om,vt))
    assert 0<wn<20
    dl=cd*wn*x0
    vl=(lam/2-dl).lower()
    vm=safe_min(vm,vl)
    assert vl>0 and 1/c>be
    pe=up(2*dl/vl)
    le=up((ab((1+lam/2)*w0/x0-2)+w0/x0*dl+2*dl/vl+(2+2*dl/vl)*pe.expm1())*x0/omega(x0))
    peak=le
    cur=le
    for (a,b,(w,p,v),(ep,ew,om,vt)) in zip(e,e[1:],panels,work):
        stp=time0(b-a)
        pe=up(pe+stp*ep)
        stat=up((ew+lam*scale*mag(p)*pe.expm1()/(vt.lower()*om))/(1-be*vt.upper()))
        cur=safe_max(cur,up(stat+(cur-stat)*((be-1/vt.lower())*stp).exp()))
        if b<e[-1]:peak=safe_max(peak,cur)
    vr=c-kbeta*wn*R(2)**(-1-be)*xu**(-be)
    assert vr>lam/(1-be)
    vm=safe_min(vm,vr.lower())
    right=up(lam*scale*panels[-1][1](1)*pe.exp()/(vr*omega(xu)*(1-be*c)))
    full=safe_max(cur,right)
    rp=[x[0] for x in work];rw=[x[1] for x in work[:-1]]
    doc=dict(branch=j,degree=d,L=-100,U=416,edges=e,unit=4*S,c=c,Pscale=scale,Vmin=vm,Wnorm=wn,W0=w0,interior=peak,F=full,
        p_error=pe,V_error=ve,velocity_nodes=error,geom_err=geom_err,tailV=tailV,left_error=le,order=order,terms=terms,
        max_rp=safe_max(rp),max_rw=safe_max(rw),rp_loc=e[rp.index(safe_max(rp))]/(4*S),rw_loc=e[rw.index(safe_max(rw))]/(4*S))
    say('checked',j,show({k:v for k,v in doc.items() if k!='edges'}))
    folder=Path(f'b{j}')
    folder.mkdir(exist_ok=True)
    save(str(folder/'panels'),[[[t.str(50) for t in p.coeffs()] for p in row] for row in panels])
    bind(folder/'panels.json')
    save(str(folder/'center'),doc)
def solve(j):
    precise.start=time.monotonic()
    e=grid()
    panels=build(j,e)
    blocks,mom,c=initmom(e,panels)
    tailV=bound_tail(e,panels,c)
    error=velocity(e,panels,blocks,mom,c)
    verify(j,e,panels,c,tailV,error)
if __name__=='__main__':
    for j in map(int,sys.argv[1:]):solve(j)
