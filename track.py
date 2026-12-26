"""Rigorous two-variable enclosure for point-symmetric rolling loops."""
from flint import arb as A,ctx
from fractions import Fraction as Q
from pathlib import Path
import json,sys
ctx.prec=180

def need(b):
    if not b:raise ValueError('invalid or inconclusive record')

def real(s):
    need(type(s) is str)
    x=Q(s)
    return A(x.numerator)/x.denominator

class J:
    def __init__(s,x,a=0,b=0):
        s.x,s.a,s.b=A(x),A(a),A(b)
    def __add__(s,t):return J(s.x+t.x,s.a+t.a,s.b+t.b)
    def __neg__(s):return J(-s.x,-s.a,-s.b)
    def __sub__(s,t):return s+(-t)
    def __mul__(s,t):return J(s.x*t.x,s.a*t.x+s.x*t.a,s.b*t.x+s.x*t.b)
    def step(s,f,g):return J(f,g*s.a,g*s.b)
    def inv(s):return s.step(1/s.x,-1/(s.x*s.x))
    def sqrt(s):
        need(s.x>0)
        q=s.x.sqrt()
        return s.step(q,1/(2*q))
    def cos(s):return s.step(s.x.cos(),-s.x.sin())
    def sin(s):return s.step(s.x.sin(),s.x.cos())

def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def add(a,b):return [x+y for x,y in zip(a,b)]
def mul(z,a):return [z*x for x in a]
def length(a):return dot(a,a).sqrt()

def evaluate(points):
    z=mul(J(-1),[sum(line,J(0)) for line in zip(*points)])
    # Middle segment is 2z, hence its quaternion uses angle |z|.
    c=length(z);axis=mul(c.inv(),z)
    C=c.cos();V=mul(c.sin(),axis)
    D=-c*c.sin();W=mul(c*C,axis)
    half=c
    for v in points[::-1]:
        a=length(v)
        half=half+a
        r=mul(a.inv(),v)
        co=a.cos();si=a.sin()
        p=dot(r,V);q=dot(r,W)
        D,W=co*D-si*q-a*(si*C+co*p),add(W,mul((co-J(1))*q+si*D+a*(-si*p+co*C),r))
        C,V=co*C-si*p,add(V,mul((co-J(1))*p+si*C,r))
    return C,D,2*half.x

def verify(d,verbose=True):
    need(type(d) is dict and set(d)=={'vectors','adjust','radius','upper'})
    v=d['vectors'];ids=d['adjust']
    need(type(v) is list and v and all(type(a) is list and len(a)==2 for a in v))
    need(type(ids) is list and len(ids)==2 and all(type(i) is int and 0<=i<2*len(v) for i in ids) and ids[0]!=ids[1])
    r=real(d['radius']);upper=real(d['upper']);need(r>0 and upper>0)
    def build(box):
        vals=[]
        for i,t in enumerate(sum(v,[])):
            x=real(t)
            if box and i in ids:x+=(-r).union(r)
            vals.append(J(x,int(i==ids[0]),int(i==ids[1])))
        return [vals[i:i+2] for i in range(0,len(vals),2)]
    c,h,_=evaluate(build(False))
    a,b,w,z=[x.mid() for x in [c.a,c.b,h.a,h.b]]
    m=a*z-b*w
    need(abs(m)>0)
    C,H,L=evaluate(build(True))
    need(L<upper)
    errors=[]
    for i,(f,g) in enumerate([(z/m,-b/m),(-w/m,a/m)]):
        E=abs(f*c.x+g*h.x)+r*(abs(int(i==0)-f*C.a-g*H.a)+abs(int(i==1)-f*C.b-g*H.b))
        need(E<r)
        errors.append(E)
    if verbose:
        print('segments',2*len(v)+1,'length',L.str(12),'below',d['upper'])
        print('box image errors',*(x.str(8) for x in errors))
    return L

if __name__=='__main__':
    records=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'tracks.json').read_text())
    need(type(records) is list and records)
    for d in records:verify(d)
