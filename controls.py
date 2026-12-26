"""Challenge the polygon inclusion test."""
from track import *
from copy import deepcopy
d=json.loads(Path('tracks.json').read_text())[0]
cases=[]
for key,x in [('vectors',[]),('extra',0),('radius','0'),('radius','1e-18'),
              ('radius','0.1'),('upper','15.24867'),('upper','-3'),('adjust',[0,0]),
              ('adjust',[True,3]),('adjust',[0,100]),('adjust',[1]),('adjust',[0,0,3])]:
    cases.append(dict(d,**{key:x}))
for i in range(10):
    e=deepcopy(d)
    e['vectors'][i//2][i%2]=str(Q(e['vectors'][i//2][i%2])+Q(1,10000))
    cases.append(e)
for row in cases:
    try:verify(row,False)
    except ValueError:continue
    raise ArithmeticError('invalid claim accepted')
print(len(cases),'invalid, perturbed or insufficient trials rejected')
