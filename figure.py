"""Illustrate the ordinary minimizer, robust polygon and angular sensitivity."""
from direct import *
from scipy.integrate import quad
import matplotlib.pyplot as plt
p=.826114765984970336
w=4*ellipk(p)
T=10.939958456004
C=2*(2*p-1)*w*w
points=polygon(json.loads(Path('tracks.json').read_text())[0])
a=np.array(points)
vertices=np.vstack(([0,0],a.cumsum(axis=0)))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,
   'axes.spines.right':False,'axes.edgecolor':'#b2bec7','text.color':'#16304A',
   'axes.labelcolor':'#16304A','xtick.color':'#365064','ytick.color':'#365064'})
fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(10.6,3.35),width_ratios=[1.,1.,1.2],layout='constrained')
blue='#005F72';red='#CB591D'
curve=centerline(p).sol(np.linspace(0,1,801))*T
curve-=curve[:,200:201].copy()
ax.plot(*curve,lw=2,c=blue)
ax.plot(*curve[:,200],marker='o',c='#16304A',ms=5)
bx.plot(*vertices.T,lw=1.8,c=red)
bx.scatter(*vertices.T,s=13,c=red)
bx.plot(0,0,'o',c='#16304A',ms=5)
for b in [ax,bx]:
    b.set(aspect='equal',xlim=(-2.8,2.8),ylim=(-2.8,2.8),xticks=[-2,0,2],yticks=[-2,0,2])
    b.set_xlabel('Distance / nominal radius')
ax.set_title('A   Shortest ordinary loop',loc='left',fontweight='bold',fontsize=10)
bx.set_title('B   Robust polygon',loc='left',fontweight='bold',fontsize=10)
cx.set_title('C   Angle error',loc='left',fontweight='bold',fontsize=10)
for b in [ax,bx,cx]:
    b.set_axisbelow(True);b.grid(color='#dae5ec',lw=.6)
xs=np.linspace(.92,1.08,181)
val=[quad(lambda y:y*y/np.sqrt(y**4+C*y*y+w**4),0,t*T)[0] for t in xs]
rob=[abs(float(pose(points,t)[0])) for t in xs]
cx.plot(xs,np.abs(np.array(val)-np.pi)*180/np.pi,c=blue,lw=2,label='Ordinary')
cx.plot(xs,2*np.arcsin(rob)*180/np.pi,c=red,lw=2,label='Robust')
cx.set(xlabel='Nominal radius / actual radius',ylabel='Deviation from 180° (degrees)',xticks=[.92,1.,1.08])
cx.legend(frameon=False,loc='upper center')
fig.savefig('tracks.png',dpi=220)
