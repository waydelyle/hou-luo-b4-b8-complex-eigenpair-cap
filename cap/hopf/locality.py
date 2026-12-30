"""Apply M to compact primitives, with off-diagonal Young bounds."""
from transfers import *
def localized(pr,sec,edges,order):
    assert edges[0]==ed[0] and edges[-1]==ed[-1] and set(edges)<=set(ed)
    n=len(edges)-1
    k0=pr if order==1 else sec
    k1=sec if order==1 else [q*geom(b-a)[1]**2/2 for q,a,b in zip(sec,ed,ed[1:])]
    sums=[sum(k0[ed.index(a):ed.index(b)]) for a,b in zip(edges,edges[1:])]
    out=[]
    for i,(a,b) in enumerate(zip(edges,edges[1:])):
        # Allow the one-unit extension to the left, already before all sources.
        far=[]
        for j,(u,v) in enumerate(zip(edges,edges[1:])):
            if i==j:continue
            # Sum individual source costs on the separated side.
            f=zero
            for m in range(ed.index(u),ed.index(v)):
                gap=safe_max(a-ed[m+1],ed[m]-b)
                assert gap>=0
                cost=up(k0[m].sqrt())
                if gap>0:
                    t=(-2*dt(gap)).exp()
                    mul=k*t/(1-t)
                    if order==2:mul*=t if j<i else R(4)/3
                    cost=safe_min(cost,up(mul*k1[m].sqrt()))
                f+=cost
            far.append((up(f),j))
        # For any subset use norm one on its union, triangle on the rest.
        # Start with the whole support, remove the most separated blocks.
        near=sum(sums); total=zero
        best=up(near.sqrt())
        for f,j in sorted(far,key=lambda z:float(z[0]/sums[z[1]].sqrt())):
            near-=sums[j];total+=f
            if near>0:best=safe_min(best,up(near.sqrt()+total))
        out.append(best)
    return out
