"""Rigorous interpolation, exterior, second variation and functional majorants."""
from model import *
import model as mo
from weight import *
ctx.prec=128
rst=R('1e-6')
def maximum(*args):return safe_max(t.upper() for t in args)
def minimum(*args):return safe_min(t.lower() for t in args)
def small(*args):return safe_min(t.upper() for t in args)
def up(t):return t.upper()
def ab(t):return t.abs_upper()
def big(t):return R(0,t)
def secant(doc,panels):
    ws=vss=zero
    for i,(w,p,v) in enumerate(panels):
        h=(X(mo.edges[i+1]-mo.edges[i])-1)/2
        arg=Poly([(1+h)/h,1])
        ws=safe_max(ws,mag(w.derivative()*arg))
        vss=safe_max(vss,mag((v.derivative()*arg).derivative()*arg))
    assert ws>R(doc['W0'])
    delta=R('1e-14')
    assert delta<dt(safe_min(b-a for a,b in zip(mo.edges,mo.edges[1:])))/2
    return up(2*R(doc['V_error'])/delta+ws*MK(delta)+vss*delta)
def env(A,B,info,panels):
    # simultaneous cell enclosure with exact derivative comparison
    c,lam,ve,pe,fe,scale,vse=info
    j=bisect_right(mo.edges,A)-1
    assert A<B<=mo.edges[j+1] and 0<=j<len(panels)-1
    w,p,v=panels[j]
    h=(X(mo.edges[j+1]-mo.edges[j])-1)/2;m=1+h
    arg=Poly([m/h,1])
    a=R(A-mo.edges[j])/12800
    x=(R(A)/12800).exp()
    dt=R(B-A)/12800
    ratio=dt.exp()
    xx=x.union(x*ratio)
    t=((a.union(a+dt)).exp()-m)/h
    vt=v(t)+big(ve)
    vs=(v.derivative()*arg)(t)+big(vse)
    om=omega(xx)
    # Cancel the leading X analytically to avoid an artificial S floor.
    def divx(poly):
        a=poly(0)/m
        return (a+(poly-a*Poly([m,h]))(t)/(m+h*t))/X(mo.edges[j])
    q=lam*scale*divx(p)*(1+big(pe.expm1()))/vt
    g=divx(w)+big(fe*ab(om/xx))
    return dt,xx,vt,vs,q,g
def advance(old,target,decay):
    # Convex interval update, with a signed target if needed.
    return old*decay+(1-decay)*target
def raise_to(old,target,decay):
    # Positive upper solution; use a safe upper endpoint regardless of monotonicity.
    return advance(old,target,decay).upper()
def epD():
    return Ak(xs)+k*xs.log()+k
@lru_cache(None)
def mod(ms):
    return moduli(R(ms)/12800)
def sbounds(ed,info,panels):
    c,lam,ve,pe,fe,scale,vse=info
    ss=[R(a)/12800 for a in ed]
    ex=[s.exp() for s in ss]
    om=[omega(x) for x in ex]
    # Begin inside the core of the validated left expansion, at -36.
    a0=R(-36).exp()
    assert a0<ex[0]<R("1e-5") and epD()>0 and lam>0
    # m=m0*ell+mz, delta=d/X=d0*ell+dz.
    M=big(9000*a0)
    D=-4/c**2+big(150000*a0)
    mz=up(130*a0)
    dz=up(200*a0)
    # Entire-ball integral and transport majorants in units of omega.
    mb=up(26000*a0)
    m2=up(2000000*a0)
    margins=load('margins.json')
    Gb,Fb,Nb=R(3),R(500),up(R(margins['Nleft']))
    assert Nb>0
    Jm=[];Jd=[];El=[];Tr=[];Gnodes=[]
    Es=[];Ek=[];Nvals=[];Kn=[]
    globalS=zero; envs=[]
    tight=0
    for i,end in enumerate(ed):
        start=ed[i-1] if i else -460800
        # refine independently of projection
        dr=4 if -20000<=start<=16000 else (20 if -40000<=start<=48000 else 160)
        cells=sorted(set([start,end]+list(range((start//dr+1)*dr,end,dr))+mo.edges[bisect_right(mo.edges,start):bisect_left(mo.edges,end)]))
        J=zero;T=zero;E=one
        sr=zero;lr=zero;cr=zero;ns=Nb; hull=None; mz0=mz;dz0=dz; jumpm=jumpd=zh=zero
        for A,B in zip(cells,cells[1:]):
            dt,xx,V,Vs,q,g=env(A,B,info,panels)
            assert V>0 and q>0 and dt>0 and xx>0 and omega(xx)>0
            Z=V-lam/2
            z=small(cd*xx,lh/2+epD()*supom)
            z=zlocal(B,z)
            dm=Z/V**2
            b=((1+lam)*g-2*q)/V**2
            a=(q/lam-g)/V+b/2
            rateD=1+1/V
            e=(-dt*rateD).exp()
            Mn=M+dm*dt
            Dn=advance(D,a/rateD,e)
            mzn=up(mz+lam*z*dt/V**2)
            dzn=raise_to(dz,ab(b)*z/rateD,e)
            if i:
                # S is regular part of d/ds(f_X).
                gs=(q-g)/V
                qp=q*(lam/V-2-Vs/V)
                gp=gs-g
                cm=(qp-gp-gs*Vs)/V
                cb=(2*q-g)/V**2
                cp=(2*qp-gp)/V**2-2*cb*Vs/V
                cd0=rateD/V+Vs/V**2
                cl=gs*dm+(qp-q*Vs/V)/(lam*V)-a/V-cp/2
                cz=-gs*lam/V**2-b/V-cp
                ma=M.union(Mn)
                da=D.union(Dn)
                # (f/X)_{tt}, regular part after one frozen log term
                mcoef=cm-2*(gs-g)
                dcoef=cd0+2*rateD
                elcoef=mcoef*ma+dcoef*da+cl-2*(q/(lam*V)-cb/2)
                zcoef=cz+2*cb
                fac=(ex[i-1]/xx)**2
                now=[x*fac for x in (elcoef,mcoef,dcoef,zcoef,cp-cb)]
                hull=now if hull is None else [a.union(b) for a,b in zip(hull,now)]
                jumpm=up(jumpm+dt*lam*z/V**2)
                jumpd=up(jumpd+dt*(rateD*safe_max(dz,dzn)+ab(b)*z))
                zh=safe_max(zh,z)
                lr=safe_max(lr,ab(cb))
            J=up(J+dt*lam/V**2)
            T=raise_to(T,ab(b)/rateD,e)
            E=E*e
            M,D,mz,dz=Mn,Dn,mzn,dzn
            # Z2: solve three triangular transport inequalities, on the whole rstar ball.
            Vb=V+big(rst*ah)
            lab=lam+big(rst*lh)
            zb=Z+big(rst*cd*ab(xx))
            aa=small(ah,lh/2+cd*xx)
            bb=small((lh*ab(zb)+lab*cd*xx)/Vb**2,lh/Vb+lab*aa/Vb**2)
            mb=up(mb+dt*bb)
            m2=up(m2+dt*2*aa*bb/Vb)
            cc=mb+small(lh*ab(1/lab-1/Vb)+2*cd*xx/Vb,lh/lab+2*aa/Vb)
            Q=up(q*xx/omega(xx)*(lab/lam)*(V/Vb)*(rst*mb).exp())
            slope=1-(1+be)*4*xx**2/(1+4*xx**2)
            decay=1/Vb+slope
            # omega slope lies in [-beta,1]; tighten dependency for thin cells.
            decay=decay.intersection(1/Vb+(-be).union(one))
            assert decay>0 and Vb>0
            ef=(-dt*decay).exp()
            assert 0<ef<1 and 0<e<1 and lab>0 and bb>0 and aa>0 and cc>0 and Q>0
            Gn=raise_to(Gb,Q/Vb/decay,ef)
            gg=safe_max(Gn,Gb)
            Fn=raise_to(Fb,(gg*aa/Vb**2+Q/Vb*cc)/decay,ef)
            ff=safe_max(Fn,Fb)
            nsrc=(2*ff*aa/Vb**2+gg*2*aa**2/Vb**3+Q/Vb*(cc**2+lh**2/lab**2+2*aa**2/Vb**2+m2))
            Nn=raise_to(Nb,nsrc/decay,ef)
            ns=safe_max(ns,Nn)
            Gb,Fb,Nb=Gn,Fn,Nn
        if i:
            H=R(end-start)/12800
            l=H.expm1()/2
            m0,m1=mod(end-start)
            osc=osclocal(end,H,small(supom*m0,2*cd*ex[i],ex[i]*m1))
            e0,m0,d0,z0,j0=hull
            reg=up(l*l*(e0.rad()*ellunit+m0.rad()*mz0+d0.rad()*dz0+z0.rad()*zh+ab(m0)*jumpm+ab(d0)*jumpd+(ab(z0)+ab(j0))*osc/2))
            rough=up(l*lr*osc/2)
            ratio=up(ex[i]/minimum(om[i],om[i-1]))
            envs.append([reg,rough,ratio])
        # evaluate g precisely at the actual node, with neighboring cell enclosure safe
        Gn=g*ex[i]/om[i]
        ratio=ex[i]/om[i]
        El.append(Gn*M+D*ratio)
        Kn.append(up(lh*ab(El[-1])+ab(Gn)*mz+ratio*dz))
        Gnodes.append(Gn);Jm.append(J);Jd.append(T);Tr.append(E)
        Nvals.append(ns)
    # For s>=L_N: whole ball V>=2.08 via kbeta, Q/omega decays at least .55.
    xb=ex[-1]
    lo=R(margins['lo'])
    offset=up(R(margins['cc_offset']))
    offset2=up(R(margins['cc2_offset']))
    assert lam-rst*lh>lo>0 and ex[-1]>1
    assert c-rst*lh-kbeta*(20+rst)*R(2)**(-1-be)*xb**(-be)>R('2.08')
    assert c+rst*ah<R('2.30') and lam+rst*lh<R('.29')
    # On right ray, decay>=.18, bb<=2, m2'<=6, cc<=mb+offset+2t.
    assert lh/R('2.08')+R('.29')*ah/R('2.08')**2<2
    assert 4*ah/R('2.08')<6
    # t*exp(-.55t)<=1, t^2*exp(-.55t)<=2.
    D0=R('.18'); vl=R('2.08')
    Q=up(Q*R("2.30")/vl)  # cover V(node)/V(ray) in Q=lambda P/V
    gt=maximum(Gb,Q/vl/D0)
    ft=maximum(Fb,(gt*ah/vl**2+Q/vl*(mb+offset+2))/D0)
    nt=maximum(Nb,(2*ft*ah/vl**2+gt*2*ah**2/vl**3+Q/vl*((mb+offset)**2+4*(mb+offset)+8+offset2+m2+6))/D0)
    # start right f using sharper center Kn and Ghat derived from W at last node
    gt0=maximum(ab(Gnodes[-1]),Q/vl/D0)
    rt=maximum(Kn[-1],(gt0*ah/vl**2+Q/vl*(mb+offset+2))/D0)
    # Left estimate from analytic origin expansion.
    left=up(2*ex[0]*(ex[0]/om[0])*R(300000))
    return envs,left,rt,safe_max(Nvals+[nt]),[mb,m2,Q,gt,ft,nt]
