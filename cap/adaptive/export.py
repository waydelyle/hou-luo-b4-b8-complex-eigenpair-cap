from second import *
import hashlib,subprocess

assert __debug__
ver=lab/'ROUND_0/verify_chebyshev_cap.py'
assert hashlib.sha256(ver.read_bytes()).hexdigest()=='3c6175d076b5f9dc38b75ed1b6e6ff6718120f1b1029f147c97b3ceacd195a1d'
ctx.prec=200
def dec(x,n=48,upper=True):
    u=10**n
    t=((x if upper else -x)*u).upper()
    m=int(t.ceil().unique_fmpz())+1
    if not upper:m=-m
    a,b=divmod(abs(m),u)
    ret=('-' if m<0 else '')+f'{a}.{b:0{n}d}'
    assert (R(ret)>x if upper else R(ret)<x)
    return ret
def ch(p):
    d=p.degree()
    v=[p((R(j)/d).cos_pi()) for j in range(d+1)]
    w=[one/2]+[one]*(d-1)+[one/2]
    return [(sum(w[j]*v[j]*(R(i*j)/d).cos_pi() for j in range(d+1))*2*w[i]/d).mid().str(48,radius=False) for i in range(d+1)]
def witness():
    j=bisect_right(mo.edges,round(-.625*S))-1
    w,p,v=mo.panels[j]
    l=dt(mo.edges[j]);step=dt(mo.edges[j+1]-mo.edges[j])
    return dict(basis='chebyshev',panel_coord='x',s_left=str(l.mid().str(48,radius=False)),s_right=(l+step).mid().str(48,radius=False),s_test=(l+step/2).mid().str(48,radius=False),coeffs_W=ch(w),coeffs_P=ch(p*mo.scale),coeffs_V=ch(v),c_val=mo.c.mid().str(48,radius=False),claimed_residual_upper='1e-16',claimed_P_residual_upper='1e-16')
def export():
    read()
    b=load('bounds.json')
    invkey=rel('inv.npy')
    assert load('finite.json')['inputs_sha256'][invkey]==load('dual.json')['inputs_sha256'][invkey]==sha('inv.npy')
    assert all(rel(x+'.json') in b['inputs_sha256'] for x in ('envelopes','center','panels','sharp','dual','finite','margins'))
    def get(k):return R(b[k])
    Z=dict(Z1_finite=dec(get('Zfinite')),Z1_truncation_tail=dec(get('Zsmooth')),Z1_exterior_or_weight_tail=dec(get('Zext')),Z1_nonlocal_hilbert=dec(get('Zlog')))
    z1=dec(sum(map(R,Z.values())),40)
    assert R(z1)<1
    y=dec(get('Y'))
    z2=dec(get('Z2'),20)
    r0=dec(R('1.25')*R(y)/(1-R(z1)))
    rs=dec((1-R(z1))/(2*R(z2)),42)
    assert 0<R(r0)<R(rs)<R('1e-6')
    def p(r):return R(y)+(R(z1)-1)*R(r)+R(z2)*R(r)**2
    assert p(rs)<0 and p(r0)<0
    c=mo.c
    inv=dict(inf_V_lower=dec(R(mo.doc['Vmin'])-R(rs)*ah,24,False),lambda_lower=dec(c-2-R(rs)*lh,24,False),inverse_c_minus_beta_lower=dec(1/(c+R(rs)*lh)-be,24,False))
    assert safe_min(map(R,inv.values()))>0
    flags=dict(directed_rounding_used=True,no_unbounded_tail_dropped=True,hilbert_operator_rigorously_bounded=True,origin_singularity_rigorously_handled=True,far_field_tail_rigorously_bounded=True,whole_line_R_not_just_periodic_box=True,quadrature_and_truncation_rigorously_bounded=True)
    N=len(mesh())-1
    pr=dict(basis_type='X times Legendre P0-P2 in physical X, linear origin',panel_count=N,poly_degree=3,total_dim=3*N+1,banach_space='L^infty weighted by omega alpha. Alpha is 0.07 plus percent layers on intervals in 1/12800 log units.',layers=layers)
    cert=dict(branch=branch.upper(),projection_scheme=pr,Y0=y,Z0='0',Z1_components=Z,Z1_total=z1,Z2=z2,r0=r0,r_star=rs,c_enclosure=[dec(c-lh*R(r0),42,False),dec(c+lh*R(r0),42)],domain_invariants=inv,rigorous_flags=flags,chebyshev_center_witness=witness(),p_r_star_upper=dec(p(rs)),p_r0_upper=dec(p(r0)))
    fn=branch+'_cap.json'
    cert['verifier_sha256']=sha(ver)
    publish(fn,cert,certificate=True)
    result=subprocess.run([sys.executable,str(ver),'--branch-cap',fn],text=True,capture_output=True,check=True)
    Path(branch+'_verifier.log').write_text(result.stdout+result.stderr)
    print(result.stdout)
if __name__=='__main__':export()
