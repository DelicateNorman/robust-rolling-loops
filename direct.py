"""Independent checks using Hamilton products and a real rotation ODE."""
import mpmath as m
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ellipk,ellipj
from track import need
import json
from pathlib import Path
m.mp.dps=85
def product(a,b):
    w,x,y,z=a
    s,t,u,v=b
    return [w*s-x*t-y*u-z*v,w*t+x*s+y*v-z*u,w*u-x*v+y*s+z*t,w*v+x*u-y*t+z*s]
def pose(edges,t):
    q=[1,0,0,0]
    for x,y in edges:
        r=m.sqrt(x*x+y*y)
        a=t*r/2
        q=product(q,[m.cos(a),m.sin(a)*x/r,m.sin(a)*y/r,0])
    return q
def polygon(row):
    v=sum([[m.mpf(y) for y in e] for e in row['vectors']],[])
    i,j=row['adjust']
    def build(a,b):
        z=v.copy();z[i]=a;z[j]=b
        x=list(zip(z[::2],z[1::2]))
        middle=tuple(-2*sum(y) for y in zip(*x))
        return x+[middle]+x[::-1]
    def fun(a,b):
        f=lambda t:pose(build(a,b),t)[0]
        return f(1),m.diff(f,1)
    a,b=m.findroot(fun,(v[i],v[j]))
    need(max(abs(a-v[i]),abs(b-v[j]))<m.mpf(row['radius']))
    edges=build(a,b)
    total=sum(m.sqrt(x*x+y*y) for x,y in edges)
    area=sum((x*v-y*u)/2 for k,(x,y) in enumerate(edges) for u,v in edges[k+1:])
    need(max(abs(area),*(abs(x) for x in fun(a,b)))<m.mpf('1e-70'))
    speed=m.sqrt(sum(m.diff(lambda t:pose(edges,t)[k],1)**2 for k in range(1,4)))
    need(speed>3)
    print('Hamilton product length',m.nstr(total,16),'axis speed',m.nstr(speed,12))
    return [(float(x),float(y)) for x,y in edges]

def circle_plate(s,p):
    w=4*ellipk(p)
    sn,cn,dn,_=ellipj(s*w,p)
    return np.array([1-2*p*sn**2,2*np.sqrt(p)*sn*dn])

def centerline(p):
    f=lambda s,x:circle_plate(s,p)
    return solve_ivp(f,(0,1),[0.,0.],method='DOP853',atol=1e-14,rtol=1e-12,dense_output=True)
def ode():
    p=m.findroot(lambda x:2*m.ellipe(x)-m.ellipk(x),(.81,.84))
    w=4*m.ellipk(p)
    V=2*(2*p-1)*w*w
    beta=lambda t:m.quad(lambda y:y*y/m.sqrt(y**4+V*y*y+w**4),[0,t])
    critical=m.findroot(lambda t:beta(t)-m.pi,11)
    print('independent critical length',m.nstr(critical,17))
    for t in [2,7,10.36,float(critical)]:
        def f(s,y):
            a,b=t*circle_plate(s,float(p))
            return (y.reshape(3,3)@np.array([[0,0,b],[0,0,-a],[-b,a,0]])).ravel()
        sol=solve_ivp(f,(0,1),np.eye(3).ravel(),method='DOP853',atol=1e-14,rtol=1e-12)
        need(sol.success)
        tr=sol.y[:,-1].reshape(3,3).trace()
        need(abs(tr-1-2*float(m.cos(beta(t))))<1e-10)
    need(np.linalg.norm(centerline(float(p)).y[:,-1])<1e-10)
    print('real rotation traces and closure within 1e-10')

if __name__=='__main__':
    polygon(json.loads(Path('tracks.json').read_text())[0])
    ode()
