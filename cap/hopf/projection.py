"""Projection estimates for arbitrary complex directions on the whole line."""
from transfers import *
import transfers as mo
ctx.prec=203
def low(x):return x.lower()
def small(*x):return safe_min(map(up,x))
def high(*x):return safe_max(map(up,x))
ep=Ak(xs)+k*xs.log()+k
kap=lh/2+ep*supom
@lru_cache(None)
def osc(width):
    return moduli(dt(width)/2)
def fields(A,B):
    i=bisect_right(e,A)-1
    assert e[i]<=A<B<=e[i+1]
    w,p,v,f,z,u=mo.panels[i]
    m,h=geom(e[i+1]-e[i])
    xx=X(A).union(X(B))
    t=((dt(A-e[i]).union(dt(B-e[i]))).exp()-m)/h
    V=v(t).real+big(ve)
    def divx(poly):
        y=poly(0)/m
        return (y+(poly-CP([m,h])*y)(t)/(m+h*t))/X(e[i])
    ww=divx(w).real
    pp=divx(p).real*scale*(1+big(pe))
    g=divx(f)+cbig(mo.fe*ab(omega(xx)/xx))
    assert V>0 and xx>0 and omega(xx)>0 and pp>0
    return xx,V,ww,pp,g,z(t)+cbig(mo.ze)
def step(old,src,damp,dt0):
    target=src/damp
    assert damp>0
    return up(old*(-dt0*damp).exp()+target*(1-(-dt0*damp).exp()))
