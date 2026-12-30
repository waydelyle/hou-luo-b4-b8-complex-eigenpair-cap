from center_check import *
# Integrate p and w using the proposal velocity in far field. Defect checked from scratch.
def extend(e,panels,c):
    ctx.cap=d+3
    from flint import arb_series
    def exppr(p):
        a=p.integral()
        return Poly(arb_series((a-a(-1)).coeffs(),prec=d+1).exp().coeffs())
    def recip(p):return Poly(arb_series(p.coeffs(),prec=d+1).inv().coeffs())
    for i,(a,b) in enumerate(zip(e,e[1:])):
        if a<4*S*48:continue
        m,h=geom(b-a)
        if a==4*S*48:prev=[p(1) for p in panels[i-1][:2]]
        v=panels[i][2]
        vi=recip(v)
        dt=recip(Poly([m,h]))*h
        t=dt*vi
        p=exppr(t*(c-2)-dt)
        w0=panels[i-1][0](1).mid()
        p0=panels[i-1][1](1).mid()
        p=p*(p0/p(-1))
        H=exppr(t)
        force=(H*p*t*vi*(c-2)).truncate(d).integral()
        w=((w0+force-force(-1))*recip(H)).truncate(d+1)
        w=w+(w0-w(-1))
        if i==len(panels)-1:w=Poly([w0/2,-w0/2])
        # Use shared dyadic endpoint values, not separately rounded endpoint evaluations.
        def fix(p,a):
            q=mid(p)
            s=q(1).mid() if not (i==len(panels)-1 and q.degree()==1) else zero
            return q+Poly([(a-q(-1)+s-q(1))/2,(s-q(1)-a+q(-1))/2]),s
        w,prev[0]=fix(w,prev[0])
        p,prev[1]=fix(p,prev[1])
        panels[i]=(w,p,v)
    return panels
def rerun(j):
    precise.start=time.monotonic()
    e=grid()
    c=R(load(ROOT/'seeds'/f'b{j}_highprec.json')['c'])
    panels=extend(e,build(j,e),c)
    blocks,mom,c=initmom(e,panels)
    tailV=bound_tail(e,panels,c)
    error=velocity(e,panels,blocks,mom,c)
    verify(j,e,panels,c,tailV,error)
if __name__=='__main__':
    ctx.threads=2
    for j in map(int,sys.argv[1:]):rerun(j)
