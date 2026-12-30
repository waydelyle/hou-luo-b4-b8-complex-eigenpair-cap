"""B8 complex center, exact moment and continuous convolution check."""
import sys
from pathlib import Path
if not __debug__: raise RuntimeError("Proof requires assertions")
prod=Path(__file__).resolve().parents[1]
sys.path.append(str(prod))
from precise import *
import precise
from flint import acb as C, acb_poly as CP, acb_series as CS
def read(folder,key):return load(folder/(key+'.json'))
doc=read(prod/'b8','center'); sharp=read(prod/'b8','sharp')
e=doc['edges']
assert e==grid()
c=R(doc['c']);a=c-2;scale=R(doc['Pscale'])
ve=R(doc['V_error']);pe=R(sharp['p_error']).expm1()
def prof():return [[Poly(list(map(R,p))) for p in row] for row in read(prod/'b8','panels')]
def cmid(p):return CP([v.mid() for v in p.coeffs()])
def sdata(p):return [[v.real.str(52),v.imag.str(52)] for v in p.coeffs()]
def cpoly(t):return CP([C(R(r),R(i)) for r,i in t])
def proposal(W):
    inp=read(prod/'seeds','b8_eigen_highprec')
    fits=[];n=inp['n']
    with ctx.workprec(610):
        edges=[R(str(t)) for t in inp['edges']]
        for i,(left,right) in enumerate(zip(edges,edges[1:])):
            def val(key):return [R(t) for t in inp[key][i*n:(i+1)*n]]
            z=[(2*t-left-right)/(right-left) for t in val('s')]
            fits.append((left,right,[Poly.interpolate(z,val(k),'barycentric') for k in ['u','u_imag']]))
    mu=C(R(inp['lambda_real']),R(inp['lambda_imag']))
    slope=4*(c+mu)/(c*(c+2*mu))
    ctx.cap=d+2
    def inv(p):return CP(CS(p.coeffs(),prec=d+1).inv().coeffs())
    def solve(t,source,x0):
        prim=t.integral()
        H=CP(CS((prim-prim(-1)).coeffs(),prec=d+1).exp().coeffs())
        force=(source*H).truncate(d).integral()
        return cmid(((x0+force-force(-1))*inv(H)).truncate(d+1))
    def fix(p,left,right):
        return p+CP([(left-p(-1)+right-p(1))/2,(right-p(1)-left+p(-1))/2])
    nodes0=nodes(d)
    f0=(slope*time0(e[0]).exp()).mid();z0=C(1)
    panels=[];i=0
    for A,B,(w,p,v) in zip(e,e[1:],W):
        m,h=geom(B-A); x=CP([m,h])
        if B<=-48*12800:
            u=CP([-mu/2]);z=CP([1]);f=x*(slope*time0(A).exp())
        else:
            if A>=192*12800:u=CP([0])
            else:
                vals=[]
                for t in nodes0:
                    s=time0(A)+(m+h*t).log()
                    while s>edges[i+1]:i+=1
                    l,r,fit=fits[i]
                    vals.append(C(*(p((2*s-l-r)/(r-l)) for p in fit)).mid())
                u=cmid(CP.interpolate(nodes0,vals,'barycentric'))
            vi=inv(CP(v));dtv=inv(x)*h*vi
            z=solve(dtv*mu,-dtv*vi*a*u,z0)
            Q=CP(p)*(a*scale)*vi
            f=solve(dtv*(1+mu),dtv*((a-mu)*CP(p)*scale*vi*z-(2*Q-CP(w))*vi*u),f0)
        f1=f(1).mid();z1=z(1).mid()
        if B==e[-1]:
            f1=z1=C(0);f=CP([f0/2,-f0/2]);z=CP([z0/2,-z0/2])
        panels.append((fix(f,f0,f1),fix(z,z0,z1),u))
        f0,z0=f1,z1
    say('built',len(panels))
    return panels
def verifyvel(panels,part,mass):
    def re(p):return Poly([getattr(v,part) for v in p.coeffs()])
    r=[list(map(re,row)) for row in panels]
    blocks,mom,m=initmom(e,r)
    tl=bound_tail(e,r,2*k*mass-2)
    err=velocity(e,r,blocks,mom,zero)
    ratio=(-2*time0(cut)).exp()
    ge=k*ratio**(terms+1)/(1-ratio)*mass+ab(r[0][0](-1))*k*R(2).log()
    ue=up(2*order*R('1.14')*(err+ge)+(1+2*order)*tl)
    say('velocity checked',part,ue)
    return m+2,ue
def run():
    precise.start=time.monotonic()
    W=prof()
    pp=proposal(W)
    save('pair',[[sdata(p) for p in row] for row in pp])
    pp=[[cpoly(p) for p in row] for row in read(Path('.'),'pair')]
    x0=time0(e[0]).exp()
    mass=up(ab(pp[0][0](-1))+sum(time0(B-A)*mag(f) for A,B,(f,z,u) in zip(e,e[1:],pp)))
    fn=safe_max(up(mag(f)/safe_min(omega(time0(A).exp()).lower(),omega(time0(B).exp()).lower())) for A,B,(f,z,u) in zip(e,e[1:],pp))
    assert fn>ab(pp[0][0](-1))/omega(x0)
    mr,ur=verifyvel(pp,'real',mass)
    mi,ui=verifyvel(pp,'imag',mass)
    mu=C(mr,mi);ue=up(ur+ui)
    say('mu',mu,fn)
    # Cancel every polynomial denominator before interval evaluation.
    errs=[]
    for A,B,(w,p,v),(f,z,u) in zip(e,e[1:],W,pp):
        m,h=geom(B-A)
        op=CP([m/h,1])
        zs=z.derivative()*op;fs=f.derivative()*op
        om=safe_min(omega(time0(A).exp()).lower(),omega(time0(B).exp()).lower())
        vm=mag(v);lo=v(unit).lower()-ve
        assert lo>0
        V=CP(v);P=CP(p)*scale;W0=CP(w)
        ez=mag(V*(V*zs+mu*z)+a*u)+ve*((2*vm+ve)*mag(zs)+ab(mu)*mag(z))+a*ue
        ef=mag(V**2*(V*fs+(1+mu)*f)-(a-mu)*P*V*z+(2*a*P-W0*V)*u)
        ef+=ve*(3*(vm+ve)**2*mag(fs)+(2*vm+ve)*ab(1+mu)*mag(f))
        ef+=ab(a-mu)*mag(P)*mag(z)*(ve+(vm+ve)*pe)
        ef+=(2*a*mag(P)*pe+mag(w)*ve)*mag(u)+(2*a*mag(P)*(1+pe)+mag(w)*(vm+ve))*ue
        errs.append([up(ez/lo),up(ef/(om*lo**2)),up(ab(a-mu)*mag(P)*(1+pe)/(lo*om)),up(mag(z)),up(mag(f)/om)])
    rz,rf,jmax,zn,_=[safe_max(v) for v in zip(*errs)]
    for i,v in enumerate([rz,rf,jmax,zn]):say('peak',i,v,e[[r[i] for r in errs].index(v)]/12800)
    assert R(doc['Wnorm'])<11 and fn<100 and ab(mu)<1 and mu.real>R('.58') and 0<a<R('.091')
    # Origin and infinity estimates in derivation_hopf.md
    f0=pp[0][0](-1)/x0;w0=W[0][0](-1)/x0
    left=ab((a/2+1+mu)*f0-2*(a-mu)/a-(4-w0)*mu/a)
    assert ab(f0)<2 and ab(w0)<2 and pp[0][1](-1).contains(1)
    rz=safe_max(rz,up(10000*x0));rf=safe_max(rf,up(2*left+R('1e8')*x0))
    xu=time0(e[-1]).exp()
    assert c-kbeta*11*xu**(-be)>2
    ut=up(kbeta*fn*xu**(-be))
    rz=safe_max(rz,ut);rf=safe_max(rf,up(ut*2*a*scale*ab(W[-1][1](1))*(1+pe)/omega(xu)))
    ze=up(rz/mu.real)
    fe=up((rf+jmax*ze)/(1+mu.real-be*c))
    out=dict(mr=mr,mi=mi,ur=ur,ui=ui,ue=ue,mass=mass,fn=fn,zn=zn,left=left,rz=rz,rf=rf,jmax=jmax,ze=ze,fe=fe)
    save('center',out);say('done',show(out))
if __name__=='__main__':
    ctx.threads=1
    run()
