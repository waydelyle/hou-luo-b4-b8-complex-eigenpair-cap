"""Recompute all lifted norms and check the final certificate with immutable verifier."""
from locality import *
from hashlib import sha256
import subprocess
assert __debug__
ctx.prec=208
ver=lab/'ROUND_0/verify_chebyshev_cap.py'
assert sha256(ver.read_bytes()).hexdigest()=='3c6175d076b5f9dc38b75ed1b6e6ff6718120f1b1029f147c97b3ceacd195a1d'
def dec(x,n=38,upper=True):
    u=10**n
    m=int(((x if upper else -x)*u).upper().ceil().unique_fmpz())+1
    if not upper:m=-m
    a,b=divmod(abs(m),u)
    ret=('-' if m<0 else '')+f'{a}.{b:0{n}d}'
    assert (R(ret)>x if upper else R(ret)<x)
    return ret
def get(name):return read(Path('.'),name)
def export():
    d=get('smooth'); adj=get('grouped'); fin=get('finite'); var=get('variations'); mid=get('center')
    assert ed==d['ed']==adj['ed']==fin['ed']
    profile=read(prod/'b8','b8_cap')
    get('origin')
    invkey=rel('inv.npy')
    assert fin['inputs_sha256'][invkey]==adj['inputs_sha256'][invkey]==sha('inv.npy')
    assert profile['inputs_sha256']['b8/panels.json']==sha(prod/'b8/panels.json')
    assert profile['inputs_sha256']['b8/center.json']==sha(prod/'b8/center.json')
    assert profile['branch']=='B8'
    assert profile['projection_scheme']['layers']==[[-16000,12800,5],[-12800,-3200,8],[-9600,-5504,15],[-8320,-6080,65]]
    rw=R('6.8755e-27')
    assert rw>R(profile['r0']) and R(var['rw']).contains(rw) and R(var['rf']).contains(R('1e-12'))
    defect=[up(R(x)) for x in fin['rows']]
    delta=safe_max(defect)
    assert delta<1
    rows=[[R(t) for t in r[:8]] for r in adj['rows']]
    local=[[[R(v) for v in pair] for pair in row[8]] for row in adj['rows']]
    assert all(len(r)==len(adj['bins'])-1 for r in local)
    assert len(rows)==len(defect)==3*len(ed)-2 and len(d['envs'])==len(ed)-1
    def lift(cols):
        vals=[up(cols[0]*X(ed[0])/omega(X(ed[0])))]
        for i,(a,b) in enumerate(zip(ed,ed[1:])):
            vals.append(up(sum(cols[1+3*i:4+3*i])*X(b-a)*omega(X(a))/omega(X(b))))
        return safe_max(vals)
    def cost(cols):
        vals=list(map(up,cols))
        largest=safe_max(vals)
        return lift(vals),lift([t*largest/(1-delta) for t in defect])
    A=up(1+sum(cost([e*lh+v+r for e,j,v,n,r,_,_,_ in rows])))
    print('A',A,'delta',delta)
    Z=[]; prims=[]
    for k0 in (0,2):
        prim=[];second=[];un=[]
        for i,(a,b) in enumerate(zip(ed,ed[1:])):
            l=(X(b-a)-1)/2
            Linf,L2=map(R,d['envs'][i][k0:k0+2])
            un.append(up(Linf*R(d['envs'][i][-1])))
            prim.append(up(2*l**3*X(a)**2*L2**2/12))
            second.append(up(prim[-1]*l*l/6))
        q=up(sum(prim).sqrt());Q=up(sum(second).sqrt())
        small1=localized(prim,second,adj['bins'],1)
        small2=localized(prim,second,adj['bins'],2)
        peak=safe_max(un)
        def composed(row,blocks):
            e,j,v,n,r,u,w,origin=row
            err=sum(x*t for x,(t,_) in zip(small1,blocks))
            grad=sum(x*t for x,(_,t) in zip(small2,blocks))
            return safe_min(up(q*j),up(safe_min(up(q*u),up(err))+safe_min(up(Q*w),up(grad))+peak*origin))+peak*r
        b0,b1=cost([composed(row,blocks) for row,blocks in zip(rows,local)])
        print('component',k0,'sup',safe_max(un),'primitives',q,Q,'composition',b0,b1)
        prims.append([q,Q,b0,b1])
        Z.append([up(safe_max(un)+b0),b1])
    ext=up(A*(R(d['left'])+R(d['right'])))
    CW=up(A*R(var['gw'])); CWf=up(A*R(var['fw']))
    yy=up(A*R(mid['fe'])); yp=up(CW*rw)
    print('Y',yy,yp,'Z1',sum(map(sum,Z))+ext+CWf*rw)
    comp=dict(Z1_finite=dec(Z[0][1]+Z[1][1],20),Z1_truncation_tail=dec(Z[0][0],13),Z1_exterior_or_weight_tail=dec(ext,15),Z1_nonlocal_hilbert=dec(Z[1][0],13),Z1_profile_perturbation=dec(CWf*rw,30))
    z1=dec(sum(map(R,comp.values())),14)
    y=dec(yy+yp,30);z2=dec(A*R(var['ff']),4)
    assert R(z1)<1
    r0=dec(R('1.25')*R(y)/(1-R(z1)),30)
    rs=dec(safe_min(up(R('5e-13')),up((1-R(z1))/(2*R(z2)))),32)
    assert 0<R(r0)<R(rs)<R('1e-12')
    def poly(r):return R(y)+(R(z1)-1)*R(r)+R(z2)*R(r)**2
    assert poly(rs)<0 and poly(r0)<0 and R(z1)+R(z2)*R(rs)<1
    def enc(x):
        x=R(x)
        return [dec(x-lh*R(r0),30,False),dec(x+lh*R(r0),30)]
    re=enc(mid['mr']);im=enc(mid['mi'])
    def ball(x):return R(x[0]).union(R(x[1]))
    mu=C(ball(re),ball(im));c=ball(profile['c_enclosure'])
    assert 0<mu.real<1 and mu.imag>0 and mu.real>(c-2)/8
    gaps=[(mu-s).abs_lower() for s in [0,c/2-1,c-2,1,c]]
    assert safe_min(gaps)>0
    flags=dict(profile['rigorous_flags'],true_solution_W_star_uncertainty_propagated=True,nontrivial_eigenfunction_certified=True,symmetry_modes_strictly_excluded=True)
    pr=dict(basis_type='X times Legendre P0-P2 in physical X and a linear origin',panel_count=len(ed)-1,poly_degree=3,total_dim=len(rows),banach_space='Complex L^infty with denominator omega on R')
    cert=dict(branch='B8',eigenvalue_type='complex_conjugate_unstable',projection_scheme=pr,profile_r0='6.8755e-27',c_enclosure=profile['c_enclosure'],Y0=y,Z0='0',Z1_components=comp,Z1_total=z1,Z2=z2,r0=r0,r_star=rs,lambda_real_enclosure=re,lambda_imag_enclosure=im,rigorous_flags=flags,
        estimates=dict(A_upper=dec(A,7),inverse_defect_upper=dec(delta,18),C_W=dec(CW,4),C_Wf=dec(CWf,2),Y_center=dec(yy,39),Y_profile=dec(yp,32),p_r0_upper=dec(poly(r0),32),p_r_star_upper=dec(poly(rs),32),symmetry_gaps_lower=[dec(v,23,False) for v in gaps]))
    target=Path('b8_hopf_eigen_cap.json')
    cert.update(verifier_sha256=sha(ver),profile_sha256=sha(prod/'b8/b8_cap.json'),
                profile_center_sha256=sha(prod/'b8/center.json'),profile_panels_sha256=sha(prod/'b8/panels.json'))
    publish(target,cert,certificate=True)
    test=subprocess.run([sys.executable,str(ver),'--eigen-cap',str(target)],text=True,capture_output=True)
    Path('verifier.log').write_text(test.stdout+test.stderr)
    print(test.stdout,test.stderr)
    assert test.returncode==0
if __name__=='__main__':export()
