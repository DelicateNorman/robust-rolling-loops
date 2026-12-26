"""Algebra in the turning-angle proof and checks of a change of variables."""
from track import need
import sympy as s
import mpmath as m
a,b,c,y,k,x,w=s.symbols('a b c y k x w')
q=(1-(k-b)**2)*((k+b)**2+c)/4
need(s.expand(q.diff(k)/2+k**3/2-(1+2*b*b-c)*k/4-b*(1+c)/4)==0)
z=c*y+4*b*b*y/(1+y)
D=z+4*b*b+c
G=c*(1+y)+4*b*b/(1+y)
def eq(f):need(s.cancel(f)==0)
eq(D**2-16*b*b*z-G**2)
eq(4*z/(D+G)-2*y/(1+y))
eq((D+G)*z.diff(y)**2/(2*z*G**2)-1/(y*(1+y)))
T=(1-x)/(1+w*x)
eq(T.diff(x)**2*x*(1-x)*(1+w*x)-T*(1-T)*(1+w*T))
eq(1/(1+w*T)-(1+w*x)/(1+w))
print('curvature polynomial, pairing, measure factors and involution verified')

m.mp.dps=65
for b,c in [(m.mpf(1)/7,m.mpf(1)/5),(m.mpf(3)/5,m.mpf(4)/9),(m.mpf(4)/3,m.mpf(7)/9)]:
    X=1-c-4*b*b
    A=(X+m.sqrt(X*X+4*c))/(2*c)
    w=c*A*A
    for mode in [1,2]:
        def first(s):
            return (b+m.cos(s))**mode/m.sqrt((2*b+m.cos(s))**2+c)
        def second(t):
            y=A*m.sin(t)**2
            return (b*(1-y)/(1+y) if mode==1 else b*b+c*y)/m.sqrt(1+w*m.sin(t)**2)
        a=m.quad(first,[0,m.pi/2,m.pi])
        z=2*m.sqrt(A)*m.quad(second,[0,m.pi/2])
        need(abs(a-z)<m.mpf('1e-50'))
print('six independent weighted integral comparisons within 1e-50')
