"""Arb verification of elliptic constants, rotations and a robust cost bound."""
from flint import arb as A, acb as C,ctx
from track import need
ctx.prec=180

def equation(x):
    z=C(x)
    return (z.elliptic_k()-2*z.elliptic_e()).real

def constants():
    lo=A('0.8261147659849703361')
    hi=A('0.8261147659849703363')
    need(equation(lo)<0<equation(hi))
    m=lo.union(hi)
    v=4*C(m).elliptic_k().real
    E=2*(2*m-1)*v*v;B=v**4
    need(112<E<113 and 7429<B<7430)
    pi=A.pi()
    need(32*pi**4*4>7430+121*(113-8*pi*pi))
    print('elliptic parameter, curvature energy and squared force',*(x.str(16) for x in [m,E,B]))
    return E,B

def angle(x,E,B):
    def f(u,analytic):
        return u*u/(u**4+E*u*u+B).sqrt(analytic=analytic)
    return C.integral(f,0,x,rel_tol=1e-17,abs_tol=1e-17).real

if __name__=='__main__':
    E,B=constants()
    lo=A('10.93995845');hi=A('10.93995846')
    need(angle(lo,E,B)<A.pi()<angle(hi,E,B))
    print('ordinary half-turn length in (10.93995845,10.93995846)')
    a=A('10.36')
    b=angle(a,E,B)
    result=a+(8*(b/2).cos()).sqrt()
    need(result>A('11.55969'))
    print('robust lower bound',result.str(13))
