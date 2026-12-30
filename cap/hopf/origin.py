"""Strict origin constants for the center and for the linearized map."""
from transfers import *
import transfers as mo
def audit():
    loaded()
    x=X(ed[0])
    assert x<R('2e-17') and R(doc['Wnorm'])<11 and 11*cd<9 and cd<1
    assert mo.fn<18 and ab(mo.mu)<R('.6') and ab(a-mo.mu)<R('.51') and mo.mu.real>R('.58')
    assert lh<3 and 0<a<R('.091') and ab(mo.w0)<2
    for i,A in enumerate(e[:-1]):
        if A>=ed[0]:break
        m,h=geom(e[i+1]-A)
        assert mag(mo.panels[i][0]-CP([m,h])*X(A)*mo.w0)<50*X(A)**2
    v=R('.044');m=R('.58')
    assert a/2-9*x>v
    # Coefficients of X in the indicated differences.
    inv=9/(v*(a/2))
    P=(18/v)*(18*x/v).exp()
    C0=2/a;H0=ab(4-mo.w0)*C0
    C1=P/v+inv; Q1=a*C1
    H1=(2*Q1+50)/v+ab(4-mo.w0)*inv
    zz=(ab(mo.mu)*9+a*cd*mo.fn)/(v*m)
    u=ab(mo.mu)/2+cd*mo.fn*x
    zzmax=1+zz*x
    cz=C1*zzmax+C0*zz
    G=ab(a-mo.mu)*cz+H1*u+H0*cd*mo.fn+9*ab(mo.flead)
    Y=(lh*(9/v+zz)+a*cd/v)/m
    F=ab(a-mo.mu)*(C0+x*C1)*Y+lh*(cz+G+H1/2+9*ab(mo.slope))+(H0+H1*x)*cd
    GG=9*4/c+Q1
    DD=F+ab(1-mo.mu/a)*(4/c+GG*x)*Y
    assert zz<10000 and Y<10000 and F<5000000 and DD<5000000
    assert ab(a-mo.mu)*(C0+x*C1)*x/omega(x)<R(read(Path('.'),'center')['jmax'])
    assert x/omega(x)<2 and 2*(9*2+ab(a-mo.mu)*C1+H1*u+H0*cd*mo.fn)<R('1e8')
    save('origin',dict(C1=C1,H1=H1,Z=zz,G=G,Y=Y,F=F,DD=DD))
    print(Path('origin.json').read_text())
if __name__=='__main__':audit()
