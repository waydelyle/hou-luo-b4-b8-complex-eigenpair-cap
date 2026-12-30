"""Signed adjoint functional on all input directions. Matrix rows tested before absolute values."""
from finite import *
def data(ed):
    out=[]
    ep=Ak(xs)+k*xs.log()+k
    for i,(a,b) in enumerate(zip(ed,ed[1:])):
        x,l,hm,hd,W,F=base(a,b)
        wref=omega(X(a))
        scale=[one,one]+[1/wref]*3
        # ell part includes v=-ell/2+z
        vec=[l*integ((f-w*x*(one/2))*s) for f,w,s in zip(F,W,scale)]
        coeff=[w*x*x*s for w,s in zip(W,scale)]
        con=[p[0] for p in coeff]
        err=[mag(p.right_shift(1)) for p in coeff]
        z=safe_min(up(cd*X(b)),up(lh/2+ep*supom))
        out.append((dt(b-a),hm[:2]+[x/wref for x in hm[2:]],hd[:2]+[x/wref for x in hd[2:]],vec,con,err,z,
                    [p(-1) for p in coeff],[p(1) for p in coeff],
                    [p[2] for p in coeff],[mag(p.right_shift(3))+2*mag(p-cmid(p)) for p in coeff],X(b-a)/(2*l)))
    return out
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def bins():
    c=[-39,-8,-6,-5,-4,-3.5,-3,-2.75,-2.5,-2.25,-2,-1.875,-1.75,-1.625,-1.5,-1.375,-1.25,-1.125,-1,-.875,-.75,-.70,-.65,-.6,-.55,-.5,-.45,-.4,-.3,-.2,0,.25,.5,1,1.5,2,3,4,5,7,9,12,16,24,40,72]
    return sorted(set(ed[bisect_left(ed,round(s*S))] for s in c))
def combine(B,ed,mat):
    left=X(ed[0])
    slope=mo.slope
    # unit input h. Represent B P T h by psi ell + int J z + initial errors.
    st=time.monotonic()
    out=[]
    knots=set(bins())
    for k,row in enumerate(B):
        M=zero;D0=zero;ps=row[0]*slope
        n2=zero;z1=zero;n1=zero;ne=zero;nd=zero
        local=[];e2=d2=zero
        for i in reversed(range(len(mat))):
            H,hm,hd,vec,con,err,z,vl,vr,quadratic,higher,fac=mat[i]
            j=1+3*i
            v=[M,D0,row[j],row[j+1],row[j+2]]
            ps+=dot(v,vec)
            g=up(ab(dot(v,con))+dot(map(ab,v),err))
            # Continuous exact J interpolated between its endpoint values.
            # The deviation from its chord in physical X is at most
            # the sum of absolute coefficients of degrees 2 and higher.
            x0=dot(v,vl);x1=dot(v,vr)
            nr=H*(ab(dot(v,quadratic))+dot(map(ab,v),higher))**2
            dr=H*(safe_max(ab(x0),ab(x1))+fac*ab(x1-x0))**2
            ne+=nr;nd+=dr;e2+=nr;d2+=dr
            if ed[i] in knots:
                if not i:d2+=4*ab(x0)**2
                local.append([up(e2.sqrt()),up(d2.sqrt())])
                e2=d2=zero
            n2+=H*g*g
            n1+=H*g
            z1+=H*g*z
            M=dot(v,hm)
            D0=dot(v,hd)
        ps+=slope*left*D0
        initial=up(ab(M)*10000*left+ab(D0)*5000000*left*left)
        out.append([ab(ps),up(n2.sqrt()),up(z1),up(n1),initial,up(ne.sqrt()),up((nd+4*ab(x0)**2).sqrt()),up(ab(x0)*cd*left),list(reversed(local))])
        if k%200==0:print(k,time.monotonic()-st,list(map(float,out[-1][:8])),flush=True)
    return out
def main():
    loaded()
    ed=mesh()
    f=load('finite.json')
    assert ed==f['ed']
    M=data(ed)
    a=np.load(bind('inv.npy'),allow_pickle=False)
    assert np.isfinite(a).all()
    assert a.shape==(f['N'],f['N'])
    ans=combine(([C(t) for t in row] for row in a.tolist()),ed,M)
    save('grouped',dict(ed=ed,rows=ans,bins=bins()))
    print([float(safe_max(x)) for x in list(zip(*ans))[:8]])
if __name__=='__main__':main()
