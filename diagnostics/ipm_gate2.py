"""Float test of the half-plane characteristic obstruction in a vertical flow.
An exact manufactured hydrostatic density plus harmonic strain, interior window.
"""
import json,time
from pathlib import Path
import numpy as np
from scipy.linalg import svdvals
lam=.472129736156
b=1+lam
p=lam/(2*b)
cuts=[4,8,16,32,64]
def norm(m):
    return float(svdvals(m,check_finite=False)[0])
def solve(n,kmax):
    d=1/n
    y=1+(np.arange(n)+.5)*d
    # Inputs supported in the middle half of [1,2]. No artificial wall at y=1.
    mask=(y>1.25)&(y<1.75)
    x=y[mask]
    pot=p*y**(p-1)
    # Integrate the retarded transport with zero inlet at 1.
    def transport(sign):
        phi=p*np.log(y)+sign*(pot/(p-1))/(2*b)
        return np.tril(np.ones((n,n)),-1)*np.exp(phi[:,None]-phi[None,:])*(pot*d/(2*b*y))[None,:]+np.diag(pot*d/(4*b*y))
    t0,tt,wrong=map(transport,[0,1,-1])
    I=np.eye(n)[:,mask]
    ks=list(range(kmax+1))+[2*kmax,4*kmax,8*kmax]
    res={j:[(0,0)]*3 for j in cuts}
    for k in ks:
        # Exact integral of k/2 (exp(-k |y-y'|)-exp(-k (y+y'))) on each input cell.
        delta=abs(y[:,None]-x[None,:])
        K=np.exp(-k*np.maximum(0,delta-d/2))*(-np.expm1(-k*d))/2
        K=np.where(delta==0,-np.expm1(-k*d/2),K)
        K-=np.exp(-k*(y[:,None]+x[None,:]-d/2))*(-np.expm1(-k*d))/2
        for idx,M in enumerate((t0@K,tt@(K-I),wrong@(K+I))):
            full=norm(M) if k>cuts[0] else 0
            for j in cuts:
                if k>j:val=full
                else:
                    Z=M.reshape(j,n//j,-1)
                    val=norm((Z-Z.mean(axis=1,keepdims=True)).reshape(M.shape))
                res[j][idx]=max(res[j][idx],(val,k))
    table=[]
    for j in cuts:
        row=dict(cutoff=j)
        for name,(v,k) in zip(['original','absorbed','reversed_sign'],res[j]):
            row[name]=v;row[name+'_k']=k
            if table:row[name+'_rate']=float(np.log2(table[-1][name]/v))
        table.append(row)
        print(n,row,flush=True)
    return dict(n=n,kmax=kmax,extra_k=ks[-3:],infinite_frequency_original=norm(t0@I),table=table)
if __name__=='__main__':
    start=time.monotonic()
    out=dict(scope='Empirical interior window only. Exact half-plane Darcy background with harmonic strain and vertical characteristic flow. No branch or global compactness claim.',lam=lam,p=p,
        projection='Fourier |k|<=J and J equal piecewise constant cells on 1<y<2. Unit L2 inputs on 1.25<y<1.75. Retarded transport inlet at y=1.',
        runs=[solve(n,128) for n in [128,256]])
    Path('ipm_gate2.json').write_text(json.dumps(out,indent=2)+'\n')
    print('elapsed',time.monotonic()-start)
