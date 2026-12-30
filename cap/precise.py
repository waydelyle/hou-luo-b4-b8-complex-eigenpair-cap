"""Adaptive centers. Chebyshev tail of endpoint polynomial times logarithm."""
from model import *
from bisect import bisect_left,bisect_right
from math import factorial as fac
ctx.prec=232
d=38
order=126
cut=960
terms=640
def grid():
    seg=[(-100,400),(-3,200),(-2,100),(-1.5,50),(-1,25),(-.8125,12.5),(-.75,6.25),(-.4375,12.5),(-.375,25),(-.25,50),(.25,100),(.75,200),(1.5,400),(416,0)]
    e=[]
    for (a,f),(b,_) in zip(seg,seg[1:]):
        # quarters of 1/3200
        l,r=round(4*S*a),round(4*S*b)
        step=round(4*f)
        assert not (r-l)%step
        e.extend(range(l,r,step))
    return e+[r]
def time0(a):return R(int(a))/(4*S)
@lru_cache(None)
def geom(H):
    l=time0(H).expm1()/2
    return 1+l,l
def nodes(n):return [-(R(j)/n).cos_pi() for j in range(n+1)]
def say(name,*args):
    print(name,round(time.monotonic()-start,3),*args,flush=True)
def build(j,e):
    inp=load(ROOT/'seeds'/f'b{j}_highprec.json')
    fits=[]
    n=inp['n']
    with ctx.workprec(580):
        edges=[R(str(t)) for t in inp['edges']]
        for i,(a,b) in enumerate(zip(edges,edges[1:])):
            def val(key):return [R(t) for t in inp[key][i*n:(i+1)*n]]
            z=[(2*t-a-b)/(b-a) for t in val('s')]
            fits.append((a,b,[Poly.interpolate(z,val(k),'barycentric') for k in ['w','p','V']]))
    with ctx.workprec(322):
        c=R(inp['c'])
        z=nodes(d)
        panels=[];i=0
        for a,b in zip(e,e[1:]):
            m,h=geom(b-a)
            vals=[]
            for l,u in enumerate(z):
                if l==0 and panels:
                    vals.append(last)
                    continue
                s=time0(a)+(m+h*u).log()
                if b<=-48*4*S:
                    y=s.exp()
                    row=[4/c*y,y,c/2-1]
                elif a>=192*4*S:
                    row=[base[0]*((192-s)/c).exp(),base[1]*(2*(192-s)/c).exp(),c]
                else:
                    while s>edges[i+1]:i+=1
                    l0,l1,ps=fits[i]
                    row=[p((2*s-l0-l1)/(l1-l0)) for p in ps]
                vals.append([v.mid() for v in row])
            last=vals[-1]
            if b==192*4*S:base=last
            w,p,v=[Poly.interpolate(z,list(row),'barycentric') for row in zip(*vals)]
            if b==e[-1]:w=Poly([vals[0][0]/2,-vals[0][0]/2])
            panels.append((w,p,v))
    say('panels',len(panels))
    return panels
@lru_cache(None)
def expmom(H):
    with ctx.workprec(880):
        r=time0(H);l=r.expm1()/2
        z=Poly([-(1+l)/l,1/l])
        prows=[(z**i).coeffs()+zeros(d-i) for i in range(d+1)]
        a=[(r*i).expm1()/i if i else r for i in range(-2*terms,2*terms+d+1)]
        T=Mat([a[i:i+d+1] for i in range(0,4*terms+1,2)])*Mat(prows).transpose()
    return T
def initmom(e,panels):
    blocks={}
    for i,(a,b) in enumerate(zip(e,e[1:])):
        blocks.setdefault(b-a,[]).append(i)
    mom=[None]*len(panels)
    for H,ii in blocks.items():
        W=Mat([[panels[i][0][k] for k in range(d+1)] for i in ii])
        vals=(W*expmom(H).transpose()).tolist()
        for i,r in zip(ii,vals):mom[i]=r
    c=-2+2*k*(panels[0][0](-1)+sum(t[terms] for t in mom))
    say('moments',c)
    return blocks,mom,c
@lru_cache(None)
def expo(gap):
    val=(-2*time0(gap)).exp()
    out=[one]
    for i in range(terms):out.append(out[-1]*val)
    return out
def far(e,blocks,mom,nodes0):
    N=len(mom)
    vals=[zeros(order+1) for _ in range(N)]
    # reference for each incoming sum is the nearest included panel's left edge
    for sign in [-1,1]:
        inc=[None]*N
        old=None
        ids=list(range(int(sign<0),terms+1))
        for i in (range(N) if sign==-1 else reversed(range(N))):
            y=[mom[i][terms-sign*r] for r in ids]
            if old is not None:
                facs=expo(abs(e[old]-e[i]))
                y=[x+b*facs[r] for x,b,r in zip(y,inc[old],ids)]
            inc[i]=y
            old=i
        for H,ii in blocks.items():
            m,h=geom(H)
            expand=[]
            for t in nodes0:
                x=(m+h*t)**(sign*2)
                row=[]
                y=x if sign==-1 else one
                for r in ids:
                    row.append(-k*y/(2*r+sign))
                    y*=x
                expand.append(row)
            rows=[]
            for i in ii:
                j=bisect_right(e,e[i]-cut)-2 if sign==-1 else bisect_left(e,e[i+1]+cut)
                if not 0<=j<N:
                    rows.append(zeros(len(ids)))
                else:
                    fac=expo(abs(e[i]-e[j]))
                    rows.append([v*fac[r] for v,r in zip(inc[j],ids)])
            v=(Mat(rows)*Mat(expand).transpose()).tolist()
            for i,r in zip(ii,v): vals[i]=[a+b for a,b in zip(vals[i],r)]
        say('far',sign)
    return vals
def lp(u):
    a=zero if u==1 else abs(1-u).log()
    b=zero if u==-1 else abs(1+u).log()
    vals=[];f=a-b
    for j in range(d+1):
        f=u*f+(R(2)/(j+1) if not j%2 else 0)
        vals.append((a+(-1)**j*b-f)/(j+1))
    return vals
@lru_cache(None)
def near(H,r,G):
    with ctx.workprec(615):
        l=time0(H).expm1()/2
        h=time0(G).expm1()/2
        b=(-time0(r)).exp()
        rows=[]
        for j,t in enumerate(nodes(order)):
            u=(1+l+l*t)*b
            a=(u-1-h)/h
            if (j==0 and r==0) or (j==order and r==H):a=-one
            if (j==0 and r+G==0) or (j==order and r+G==H):a=one
            pos=lp((-u-1-h)/h)
            neg=lp(a)
            rows.append([h/(u*R.pi())*(x-y) for x,y in zip(neg,pos)])
        return Mat(rows).transpose()
def velocity(e,panels,blocks,mom,c):
    x=nodes(order)
    vals=far(e,blocks,mom,x)
    Y=[[p[0][i] for i in range(d+1)] for p in panels]
    # batch all interactions with the same relative geometry
    groups={}
    for i,(a,b) in enumerate(zip(e,e[1:])):
        for j in range(safe_max(0,bisect_right(e,a-cut)-1),safe_min(len(panels),bisect_left(e,b+cut))):
            groups.setdefault((b-a,e[j]-a,e[j+1]-e[j]),[]).append((i,j))
    say('groups',len(groups),sum(map(len,groups.values())))
    for idx,(key,pairs) in enumerate(groups.items()):
        V=Mat([Y[j] for i,j in pairs])*near(*key)
        for (i,j),r in zip(pairs,V.tolist()):vals[i]=[a+b for a,b in zip(vals[i],r)]
        if idx%200==0:say('near',idx)
    errs=[]
    for (w,p,v),row in zip(panels,vals):
        errs.append(safe_max(ab(y+c-v(t)) for y,t in zip(row,x)))
    say('velocity',safe_max(errs),float(time0(e[errs.index(safe_max(errs))])))
    return safe_max(errs)
def bound_tail(e,panels,c):
    # Bound Chebyshev remainder for u*V. Outside nearest 3 panels use log series.
    # Include the linear origin and the zero right continuation for adjacent cells.
    co=[R(2)**(1-j)*fac(2*j-1)*R(fac(order-j))/fac(order+j) for j in range(1,d+2)]
    bounds=[]
    rho0=R('3.2')
    for i,(a,b,(w,p,v)) in enumerate(zip(e,e[1:],panels)):
        m,h=geom(b-a)
        x=Poly([m,h])
        errors=zero
        for sign in [-1,1]:
            t=R(sign)
            if i+sign<0:
                neighbor=x*w(-1)
                outer=-m/h
            elif i+sign==len(panels):
                neighbor=Poly([0])
                outer=R(10)
            else:
                j=i+sign
                u,l=geom(e[j+1]-e[j])
                neighbor=panels[j][0]((x*time0(a-e[j]).exp()-u)*(1/l))
                outer=(time0(e[j+(sign>0)]-a).exp()-m)/h
            gap=abs(outer)
            rho=gap+(gap*gap-1).sqrt()
            assert rho>rho0
            # Boundary log with a jump at the target endpoint.
            jump=(w-neighbor)(Poly([t,1])).integral()
            errors+=h*sum(a*ab(jump[j]) for j,a in enumerate(co,1))
            # Remote endpoint of the neighbor. Polynomial times a separated log.
            z=neighbor.integral()
            coeff=mag(z-z(outer))
            errors+=h*coeff*2*rho**(-(order-d-1))/((order-d)*(rho-1))
        # Remote log terms and all log(X+Y) terms. For Y -> infinity
        # control dY/X using rho >= Y/(2hX_left) for Y>=2.5 X_left.
        assert h<R('.07') and m/h>3
        errors+=8*(c+2)/(2*k)*rho0**(-(order-1))/((order+1)*(rho0-1))
        bounds.append(up(errors/pi))
    say('Chebyshev tail',safe_max(bounds),float(time0(e[bounds.index(safe_max(bounds))])))
    return safe_max(bounds)
if __name__=='__main__':
    start=time.monotonic()
    e=grid()
    for j in map(int,sys.argv[1:]):
        panels=build(j,e)
        blocks,mom,c=initmom(e,panels)
        tailV=bound_tail(e,panels,c)
        error=velocity(e,panels,blocks,mom,c)
