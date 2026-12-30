"""Signed adjoint functional on all input directions. Matrix rows tested before absolute values."""
from matrix import *
def data(ed):
    out=[]
    ep=Ak(xs)+k*xs.log()+k
    for i,(a,b) in enumerate(zip(ed,ed[1:])):
        x,l,hm,hd,W,F=base(a,b)
        wref=omega(X(a))
        scale=[one,one]+[1/wref]*3
        # ell part includes v=ell/2+z
        vec=[l*integ((f+w*x*(one/2))*s) for f,w,s in zip(F,W,scale)]
        coeff=[w*x*x*s for w,s in zip(W,scale)]
        con=[p[0] for p in coeff]
        err=[mag(p.right_shift(1)) for p in coeff]
        z=safe_min(up(cd*X(b)),up(lh/2+ep*supom))
        out.append((dt(b-a),hm[:2]+[x/wref for x in hm[2:]],hd[:2]+[x/wref for x in hd[2:]],vec,con,err,z,
                    [p(-1) for p in coeff],[p(1) for p in coeff],
                    [p[2] for p in coeff],[mag(p.right_shift(3))+2*mag(p-mid(p)) for p in coeff],X(b-a)/(2*l)))
    return out
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def combine(B,ed,mat):
    left=X(ed[0])
    slope=-4/mo.c**2
    # unit input h. Represent B P T h by psi ell + int J z + initial errors.
    st=time.monotonic()
    out=[]
    for k,row in enumerate(B):
        M=zero;D0=zero;ps=row[0]*slope
        n2=zero;z1=zero;n1=zero;ne=zero;nd=zero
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
            ne+=H*(ab(dot(v,quadratic))+dot(map(ab,v),higher))**2
            nd+=H*(safe_max(ab(x0),ab(x1))+fac*ab(x1-x0))**2
            n2+=H*g*g
            n1+=H*g
            z1+=H*g*z
            M=dot(v,hm)
            D0=dot(v,hd)
        ps+=slope*left*D0
        initial=up(ab(M)*26000*left+ab(D0)*500000*left*left)
        out.append([ab(ps),up(n2.sqrt()),up(z1),up(n1),initial,up(ne.sqrt()),up((nd+4*ab(x0)**2).sqrt()),up(ab(x0)*cd*left)])
        if k%200==0:print(k,time.monotonic()-st,list(map(float,out[-1])),flush=True)
    return out
def main():
    read()
    ed=mesh()
    f=load('finite.json')
    assert ed==f['ed']
    M=data(ed)
    a=np.load(bind('inv.npy'),allow_pickle=False)
    assert np.isfinite(a).all()
    assert a.shape==(f['N'],f['N'])
    ans=combine(([R(t) for t in row] for row in a.tolist()),ed,M)
    save('dual',dict(ed=ed,rows=ans))
    print([float(safe_max(x)) for x in zip(*ans)])
if __name__=='__main__':main()
