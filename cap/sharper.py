"""Tighten ODE residual ranges in the already certified Lobatto center."""
from center_check import *
from math import comb
def chebnorm(p,limit):
    m=mag(p)
    if m<limit:return m
    v=zeros(p.degree()+1)
    for i,c in enumerate(p.coeffs()):
        if c.is_zero():continue
        for k in range(i//2+1):
            v[i-2*k]+=c*comb(i,k)*R(2)**(int(i!=2*k)-i)
    return safe_min(m,normrow(v))
def check(j):
    precise.start=time.monotonic()
    path=Path(f'b{j}')
    doc=load(path/'center.json')
    e=doc['edges']
    pp=[[Poly([R(s) for s in p]) for p in row] for row in load(path/'panels.json')]
    c,lam,scale,ve=R(doc['c']),R(doc['c'])-2,R(doc['Pscale']),R(doc['V_error'])
    pe=2*cd*R(doc['Wnorm'])*time0(e[0]).exp()/(lam/2-cd*R(doc['Wnorm'])*time0(e[0]).exp())
    cur=R(doc['left_error']).upper()
    full=cur
    peak=cur
    top=R('1e-35')
    for i,(a,b,(w,p,v)) in enumerate(zip(e,e[1:],pp)):
        m,h=geom(b-a)
        op=Poly([m/h,1])
        ps=p.derivative()*op; ws=w.derivative()*op
        om=safe_min(lower(omega(time0(a).exp())),lower(omega(time0(b).exp())))
        vt=v(unit)+big(ve)
        ep=up((chebnorm((lam-v)*p-v*ps,top*p(unit).lower())+ve*mag(p+ps))/(vt.lower()*p(unit).lower()))
        ew=up((chebnorm(v*(w+v*ws)-lam*scale*p,top*om)+ve*(mag(w)+(2*mag(v)+ve)*mag(ws)))/(om*vt.lower()))
        pe=up(pe+time0(b-a)*ep)
        stat=up((ew+lam*scale*mag(p)*pe.expm1()/(vt.lower()*om))/(1-be*vt.upper()))
        cur=safe_max(cur,up(stat+(cur-stat)*((be-1/vt.lower())*time0(b-a)).exp()))
        if b<e[-1]:peak=safe_max(peak,cur)
    xu=time0(e[-1]).exp()
    vr=c-kbeta*R(doc['Wnorm'])*R(2)**(-1-be)*xu**(-be)
    full=safe_max(cur,up(lam*scale*pp[-1][1](1)*pe.exp()/(vr*omega(xu)*(1-be*c))))
    out=dict(F=full,interior=peak,p_error=pe)
    say('sharp',j,show(out))
    save(str(path/'sharp'),out)
if __name__=='__main__':
    for j in map(int,sys.argv[1:]):check(j)
