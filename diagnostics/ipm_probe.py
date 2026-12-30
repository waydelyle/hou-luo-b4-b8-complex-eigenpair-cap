"""Conditioning probe on a manufactured IPM density, with spectral Darcy elimination.
No learned or converged first-unstable profile is assumed.
"""
import numpy as np,json,time
from scipy.linalg import inv
from scipy.special import roots_legendre
def diff(x):
    t=x[:,None]-x[None,:]
    np.fill_diagonal(t,1.)
    w=1/np.prod(t,axis=1)
    D=w[None,:]/w[:,None]/t
    D-=np.diag(D.sum(axis=1))
    return D
def radial(M,p,L=7):
    z=-np.cos(np.pi*np.arange(p+1)/p)
    w=np.linalg.solve(np.polynomial.legendre.legvander(z,p).T,np.r_[2.,np.zeros(p)])
    n=M*p+1
    s=np.empty(n); wt=np.zeros(n); C=np.zeros(n); D=np.zeros((n,n))
    for i in range(M):
        ids=slice(i*p,i*p+p+1)
        s[ids]=-L+(2*i+1+z)*L/M
        wt[ids]+=w*L/M
        D[ids,ids]+=diff(z)*M/L
        C[ids]+=1
    return s,wt,D/C[:,None]
def test(M,p,K):
    start=time.monotonic()
    s,wt,D=radial(M,p)
    # Angular Chebyshev in t=sin(theta), K sine modes for the Dirichlet Green solve.
    t=(1-np.cos(np.pi*(np.arange(K)+.5)/K))/2
    th=np.arcsin(t); c=np.cos(th); n=len(s)
    Da=c[:,None]*diff(t)
    ds=np.kron(D,np.eye(K)); dth=np.kron(np.eye(n),Da)
    r=np.exp(np.repeat(s,K))
    ca=np.tile(c,n); sa=np.tile(t,n)
    # Angular projection by Gauss integration of the interpolated reduced density.
    y,b=roots_legendre(max(80,5*K))
    q=(1+y)*np.pi/4
    V=np.polynomial.chebyshev.chebvander(2*t-1,K-1)
    E=np.polynomial.chebyshev.chebvander(2*np.sin(q)-1,K-1)@inv(V)
    C0=np.zeros_like(ds);C1=np.zeros_like(ds)
    for k in range(1,K+1):
        j=2*k
        # H_x has a factor cos(theta) after factoring H=cos^2(theta) h.
        spec=((b*np.sin(j*q)*np.cos(q))@E)/c
        d=s[None,:]-s[:,None]
        g=-np.exp(2*d-j*abs(d))*wt[None,:]/(2*j)
        # Ur/r and Utheta/r for stream psi/r^2.
        C0+=np.kron(g,np.outer(j*np.cos(j*th),spec))
        C1-=np.kron(j*np.sign(d)*g,np.outer(np.sin(j*th),spec))
    lam=1/(1.1459+.9723)
    a=lam/(1+lam)
    w=r*r*(1+r*r)**(a/2-1)*ca**2
    Ds=ds*w[None,:];Da=dth*w[None,:]
    # Differentiate known radial and angular weights analytically.
    Ds=w[:,None]*ds+np.diag(w*(2+(a-2)*r*r/(1+r*r)))
    Da=w[:,None]*dth-np.diag(2*w*sa/ca)
    U=(ca[:,None]*Ds-sa[:,None]*Da)/r[:,None]
    R=C0@U; T=C1@U
    # Match quadratic-wall transport strain at the innermost point.
    amp=(lam/2-1-lam)/R[0].sum()
    x=np.full(len(r),amp)
    Hs=Ds@x;Ha=Da@x
    V=1+lam+R@x; W=T@x
    res=(V*Hs+W*Ha)/w-lam*x
    J=(V[:,None]*Ds+W[:,None]*Da+Hs[:,None]*R+Ha[:,None]*T)/w[:,None]-lam*np.eye(len(x))
    # Lambda column holding the physical density fixed, and one scale row.
    J=np.block([[J,(Hs/w-x)[:,None]],[np.eye(1,len(x),K*(n//2)),np.zeros((1,1))]])
    # At left all reduced amplitudes have the same trace.
    J[1:K]=np.eye(len(J))[1:K];J[1:K,0]=-1
    B=inv(J)
    return dict(M=M,p=p,K=K,N=len(J),lambda_proxy=lam,amplitude=amp,residual_inf=float(np.max(abs(res))),A_inf=float(np.linalg.norm(B,np.inf)),condition_inf=float(np.linalg.norm(B,np.inf)*np.linalg.norm(J,np.inf)),matrix_defect=float(np.linalg.norm(B@J-np.eye(len(J)),np.inf)),seconds=time.monotonic()-start)
if __name__=='__main__':
    data=[]
    for args in [(4,6,6),(8,8,8),(12,8,12),(16,10,12)]:
        data.append(test(*args));print(data[-1],flush=True)
    open('ipm.json','w').write(json.dumps(data,indent=2)+'\n')
