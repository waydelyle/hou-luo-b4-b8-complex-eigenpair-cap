from model import *
layers=[(-4000,6400,9),(-3200,-800,13),(-2560,-1400,23),(-2300,-1690,48)]
if branch=='b8':layers=[(-4000,3200,5),(-3200,-800,8),(-2400,-1376,15),(-2080,-1520,65)]
layers=[(4*a,4*b,v) for a,b,v in layers]
floor=R(7)/100
assert sum(x for _,_,x in layers)+7==100
ellunit=lh*floor+sum(2*k*supom*dt(b-a)*R(v)/100 for a,b,v in layers)
def alpha(a,b):
    return floor+sum(R(v)/100 for l,r,v in layers if a>=l and b<=r)
@lru_cache(None)
def dvalue(t):
    x=(-dt(t)).exp()
    return (k*(x.atanh()/x-1)).upper()
def zlocal(b,z):
    out=floor*z
    for l,r,v in layers:
        extra=z if b>=l else safe_min(z,(supom*dt(r-l)*dvalue(l-b)).upper())
        out+=extra*R(v)/100
    return safe_min(z,out.upper())
def osclocal(b,H,osc):
    out=floor*osc
    for l,r,v in layers:
        extra=osc if b>=l else safe_min(osc,(supom*H*dvalue(l-b)).upper())
        out+=extra*R(v)/100
    return safe_min(osc,out.upper())
