"""Verify exact Peano kernel integrals and endpoint maxima in SymPy."""
from constants import ctx
from sympy import symbols,legendre,integrate,expand,factor,Rational
x,y,t,z=symbols("x y t z",real=True)
for j in [1,2]:
    a=(y-t)**(j-1)
    b=sum(Rational(2*i+1,2)*legendre(i,x)*integrate(a*legendre(i,y),(y,t,1)) for i in range(3))
    E=expand(integrate(expand(((x-t)**(j-1)-b)**2),(t,-1,x))+integrate(expand(b*b),(t,x,1))).subs(x**2,z)
    diff=factor(E.subs(z,1)-E)
    if j==1:
        assert expand(diff-3*(1-z)*(175*z**2-40*z+17)/560)==0
        assert 4*175*17>40**2
    else:
        assert expand(diff-(1-z)*(-105*z**3+371*z**2-79*z+37)/3360)==0
        assert 4*(371-105)*37>79**2
    assert E.subs(z,1)*2==[Rational(12,35),Rational(8,315)][j-1]
    print(j,E,diff,E.subs(z,1)*2)
