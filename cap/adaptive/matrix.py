"""Analytic log moment table. The finite inverse is proposed by LAPACK and checked by Arb."""
from model import *
import model as mo
import numpy as np
from scipy.linalg import inv
ctx.prec=120
ctx.threads=2
@lru_cache(None)
def dims(H):
    a=dt(H).exp()
    h=(a-1)/2
    m=1+h
    return m,h,Poly([m,h])
def logmom(H,r,sign):
    # int t^j log|u - sign*exp(r/S)| dt, u=1+l+l*t
    m,l,x=dims(H)
    y=sign*dt(r).exp()
    a=zero if sign==1 and not r else abs(1-y).log()
    b=zero if sign==1 and r==H else abs(dt(H).exp()-y).log()
    z=(y-m)/l
    if sign==1 and not r:z=-one
    if sign==1 and r==H:z=one
    v=b-a
    out=[]
    for i in range(D+6):
        v=z*v+(R(2)/(i+1) if not i%2 else zero)
        out.append((b+(-1)**i*a-v)/(i+1))
    return out
def mult(u,x):
    return [u[0]*a+u[1]*b for a,b in zip(x,x[1:])]
@lru_cache(None)
def ulog(H):
    u=dims(H)[2]
    t=logmom(H,0,0)
    return mult(u,mult(u,mult(u,t)))
@lru_cache(maxsize=12000)
def prim(H,r):
    u=dims(H)[2]
    y=dt(r).exp()
    a=logmom(H,r,-1)
    b=logmom(H,r,1)
    diff=[i-j for i,j in zip(a,b)]
    sm=[i+j for i,j in zip(a,b)]
    d2=mult(u,mult(u,diff))
    d4=mult(u,mult(u,d2))
    s3=mult(u,mult(u,mult(u,sm)))
    u0=[R(2)/(i+1) if not i%2 else zero for i in range(D+6)]
    u1=mult(u,u0)
    u3=mult(u,mult(u,u1))
    u3log=ulog(H)
    return Mat([[(y*y*diff[i]-d2[i])/2+y*u1[i] for i in range(D+1)],
      [(y**3*diff[i]+y*y*u1[i]+s3[i]-2*u3log[i])/3 for i in range(D+1)],
      [((y**4*diff[i]-d4[i])+2*y**3*u1[i]/3+2*y*u3[i])/4 for i in range(D+1)]])
@lru_cache(None)
def moments(H,a):
    # int u^a dt, weighted by t^j
    m,l,x=dims(H)
    v=[((dt(H)*(a+j+1)).expm1()/(a+j+1) if a+j+1 else dt(H))/l for j in range(D+1)]
    z=Poly([-m/l,1/l])
    return [sum(x*y for x,y in zip((z**i).coeffs(),v)) for i in range(D+1)]
@lru_cache(None)
def powers(H,sign):
    if H==0:return Mat([[1/(R(2*j)+1) for j in range(1,11)]])
    m,l,x=dims(H)
    return Mat([[l*sum(a*b for a,b in zip(p.coeffs(),moments(H,sign*2*j))) for j in range(1,11)] for p in leg])
@lru_cache(None)
def target(H,sign):
    return Mat([moments(H,1+sign*2*i) for i in range(1,11)])
@lru_cache(None)
def coefs(G):
    m,l,x=dims(G)
    shift=Poly([-m/l,1/l])
    return Mat([[p(shift)[i] for i in range(3)] for p in leg])
@lru_cache(maxsize=28000)
def table(H,r,G):
    # Returns int t^j u D*(u_source P_i) dt as rows, j starts at 0.
    with ctx.workprec(670):
        k0=2/R.pi()
        mass=2*dims(G)[1] if G else one
        plain=Mat([moments(H,1)]+[zeros(D+1) for _ in range(2 if G else 0)])*(k0*mass)
        if r>=H+2*S or r+G<=-2*S:
            side=1 if r>0 else -1
            t=(-2*side*dt(r)).exp()
            vec=Mat(10,10)
            for i in range(1,11):vec[i-1,i-1]=-k0*t**i/(2*i+side)
            return powers(G,-side)*vec*target(H,side)+(plain if side==-1 else plain*0)
        y=dt(r).exp()
        if G:
            c=prim(H,r+G)-prim(H,r)
            d=Mat(3,3)
            for i in range(3):d[i,i]=y**(-i-1)
            K=coefs(G)*d*c
        else:
            K=Mat([prim(H,r).tolist()[0]])*(1/y)
        return plain-K*(1/R.pi())
def basis(ed):
    om=[omega(X(i)) for i in ed[:-1]]
    ell=[2*k*X(ed[0])]
    scale=[X(ed[0])]
    for a,b,w in zip(ed,ed[1:],om):
        ell.extend([2*k*(X(b-a)-1)*w,zero,zero])
        scale.extend([w]*3)
    return om,ell,scale
def matrow(A,B,ed,ell,scale,ww,bb,l,x):
    # v=ell/2+D. Pointwise bounds D on omitted far sources.
    W=Mat([[w[i].mid() for i in range(D+1)] for w in ww])
    E=[l*integ(b+w*x*(one/2)) for w,b in zip(ww,bb)]
    # Assemble all near interactions, restore separated constant part below.
    H=B-A
    a=safe_max(0,int(np.searchsorted(ed,A-17*S))-1)
    b=safe_min(len(ed)-1,int(np.searchsorted(ed,B+17*S)))
    ids=range(a,b)
    arr=[]
    if not a:arr+=table(H,ed[0]-A,0).tolist()
    for j in ids:
        arr+=table(H,ed[j]-A,ed[j+1]-ed[j]).tolist()
    Z=(W*Mat(arr).transpose()*l).tolist()
    lo=0 if not a else 3*a+1
    hi=3*b+1
    rows=[]
    for i,(w,e) in enumerate(zip(ww,E)):
        # For left sources D=k+O(exp(-34)); for right D=O(exp(-34)).
        left=e+l*integ(w*x)/2
        eps=2*l*(mag(w-mid(w))*mag(x)*R(4)+mag(w*x)*R('1e-14'))
        assert 2*k*R(-34).exp()/(1-R(-34).exp())<R('1e-14') and k*R(-44).exp()/(1-R(-4).exp())<R('1e-14')
        row=[left*z for z in ell[:lo]]+[e*z+u*v for z,u,v in zip(ell[lo:hi],scale[lo:hi],Z[i])]+[e*z for z in ell[hi:]]
        rows.append([t+big(eps*v) for t,v in zip(row,scale)])
    return rows
def generation(ed):
    st=time.monotonic()
    om,ell,scale=basis(ed)
    a=X(ed[0])
    # Individual basis weighted norms <=2, including origin.
    assert all(0<b-u<=S//2 for u,b in zip(ed,ed[1:]))
    assert 2>R('.625').exp()
    # origin output = lim f/X
    slope=[-4*z/mo.c**2 for z in ell]
    N=len(ell);M=Mat(N,N)
    for i,val in enumerate(slope):M[0,i]=val
    mm=[big(2*26000*a)]*N
    dd=[z*a+big(2*500000*a*a) for z in slope]
    for j,(A,B,w) in enumerate(zip(ed,ed[1:],om)):
        x,l,hm,hd,ww,bb=base(A,B)
        rr=matrow(A,B,ed,ell,scale,ww,bb,l,x)
        for i in range(3):
            r=3*j+i+1
            for col,(a0,b0,c0) in enumerate(zip(rr[2+i],mm,dd)):
                M[r,col]=(a0+b0*hm[i+2]+c0*hd[i+2])/w
        mm=[a+b for a,b in zip(mm,rr[0])]
        dd=[a*hd[1]+b for a,b in zip(dd,rr[1])]
        if not j%30:
            print(j,A/S,round(time.monotonic()-st,2),table.cache_info(),float(sum(M[r,i].rad() for i in range(N))),flush=True)
    print('assembled',time.monotonic()-st,flush=True)
    return M
def ident(N):
    I=Mat(N,N)
    for i in range(N):I[i,i]=1
    return I
def finish(M,ed,st):
    n=M.nrows()
    # Work with M-I and use strips to cap memory in the product.
    for i in range(n):M[i,i]-=1
    table.cache_clear();prim.cache_clear()
    arr=np.fromiter(map(float,M),float).reshape(n,n)
    pre=-inv(arr,check_finite=True)
    # M now holds M-I. Only the resulting dyadic candidate is trusted as data.
    if branch=='b8':
        residual=np.eye(n)+pre@arr
        print('Newton proposal defect before',np.linalg.norm(residual,ord=np.inf),flush=True)
        pre+=residual@pre
        print('Newton proposal defect after',np.linalg.norm(np.eye(n)+pre@arr,ord=np.inf),flush=True)
        del residual
    del arr
    print('numpy B',np.linalg.norm(pre,ord=np.inf),flush=True)
    r=[]
    with ctx.workprec(89):
        for first in range(0,n,640):
            B=Mat(pre[first:first+640].tolist())
            assert all(x.is_exact() for x in B)
            res=B*M
            for i in range(res.nrows()):
                res[i,first+i]+=1
                r.append(normrow([res[i,j] for j in range(n)]))
            del res,B
            print('strip',len(r),float(safe_max(r)),time.monotonic()-st,flush=True)
    print('defect',safe_max(r),'seconds',time.monotonic()-st,flush=True)
    assert np.isfinite(pre).all()
    np.save('inv.npy',pre)
    bind('inv.npy')
    save('finite',dict(N=n,ed=ed,defect=safe_max(r),rows=r,newton_steps=int(branch=='b8')))
if __name__=='__main__':
    st=time.monotonic()
    read()
    load('margins.json')
    ed=mesh()
    print('start',len(ed))
    M=generation(ed)
    finish(M,ed,st)
