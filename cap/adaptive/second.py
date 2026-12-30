"""A posteriori Legendre projection residual via a whole-line Fourier multiplier estimate."""
from envelope import *
def residual():
    read()
    info=mo.c,mo.lam,mo.ve,mo.pe,mo.fe,mo.scale,secant(mo.doc,mo.panels)
    ed=mesh()
    envs,left,rt,d2,tail=sbounds(ed,info,mo.panels)
    save('envelopes',dict(ed=ed,envs=envs,left=left,right=rt,d2=d2,tail=tail,vs=info[-1],layers=layers))
def evaluate():
    d=load('envelopes.json')
    adj=load('dual.json')
    finite=load('finite.json')
    inv=rel('inv.npy')
    assert finite['inputs_sha256'][inv]==adj['inputs_sha256'][inv]==sha(ROOT/inv)
    assert len(adj['rows'])==len(finite['rows'])==3*len(d['ed'])-2
    assert len(d['envs'])==len(d['ed'])-1
    ed=mesh()
    assert ed==d['ed']==adj['ed']==finite['ed'] and layers==[tuple(t) for t in d['layers']]
    defect=[R(x).upper() for x in finite['rows']]
    delta=safe_max(defect)
    assert delta<1
    rows=[[R(t) for t in r] for r in adj['rows']]
    al=[alpha(a,b) for a,b in zip(ed,ed[1:])]
    def lift(cols):
        vals=[up(cols[0]*X(ed[0])/omega(X(ed[0]))/floor)]
        for i,(a,b) in enumerate(zip(ed,ed[1:])):
            vals.append(up(sum(cols[1+3*i:4+3*i])*X(b-a)*omega(X(a))/omega(X(b))/al[i]))
        return safe_max(vals),ed[vals.index(safe_max(vals))]/S
    def cost(cols):
        cols=[up(z) for z in cols]
        largest=safe_max(cols)
        return lift(cols),lift([t*largest/(1-delta) for t in defect])
    def total(p):return up(p[0][0]+p[1][0])
    base=cost([e*lh+v+r for e,j,v,n,r,_,_,_ in rows])
    A=up(1/floor+total(base))
    J=cost([j for e,j,v,n,r,_,_,_ in rows])
    initial=cost([r for e,j,v,n,r,_,_,_ in rows])
    print('A,J,initial',base,J,initial)
    print('tail',d['left'],d['right'],d['d2'])
    Z=[]
    for k0 in range(2):
        err=[];prim=[];second=[];un=[]
        for i,(a,b) in enumerate(zip(ed,ed[1:])):
            l=(X(b-a)-1)/2
            g,t,r=[R(z) for z in d['envs'][i]]
            # Root-mean-square derivative estimate with (1-t^2) weights.
            L2=g*(R(8)/15/120).sqrt() if not k0 else t*(R(2)/3/12).sqrt()
            Linf=g*(R(8)/315).sqrt() if not k0 else (R(12)/35).sqrt()*t
            un.append(up(Linf*r))
            err.append(up(Linf*r/al[i]))
            prim.append(up(2*l**3*X(a)**2*L2**2/12))
            second.append(up(prim[-1]*l*l/6))
        q=up(sum(prim).sqrt())
        Q=up(sum(second).sqrt())
        print('second primitive',Q)
        peak=safe_max(un)
        C=cost([safe_min(up(q*j),up(q*u+Q*w+peak*origin))+peak*r for e,j,v,n,r,u,w,origin in rows])
        print('component',k0,'sup',float(safe_max(err)),ed[err.index(safe_max(err))]/S,'prim',float(q),'core',ed[prim.index(safe_max(prim))]/S,'composed',C)
        for a0,b0 in [(-31,-2),(-2,-1),(-1,-.75),(-.75,-.5),(-.5,-.3),(-.3,.3),(.3,3),(3,12),(12,100)]:
            Rg=[i for i,a in enumerate(ed[:-1]) if a0<=a/S<b0]
            print(a0,b0,float(safe_max(err[i] for i in Rg)),float(sum(prim[i] for i in Rg).sqrt()))
        Z.append([up(safe_max(err)+C[0][0]),C[1][0]])
    ext=up(A*(R(d['left'])+R(d['right'])))
    Z1=up(sum(sum(v) for v in Z)+ext)
    doc=load(seed/'center.json')
    sharp=load(seed/'sharp.json'); Y=up(A*R(sharp['F']))
    Z2=up(A*R(d['d2']))
    out=dict(A=A,J=total(J),Y=Y,Z2=Z2,Z1=Z1,Zsmooth=Z[0][0],Zlog=Z[1][0],Zfinite=Z[0][1]+Z[1][1],Zext=ext,delta=delta)
    print(show(out))
    save('bounds',out)
if __name__=='__main__':
    if '--replay' not in sys.argv:residual()
    evaluate()
