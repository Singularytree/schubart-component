"""Check the momentum ranges using rational arithmetic on the certified boxes."""
from fractions import Fraction as Q
import json
from pathlib import Path
L=json.loads(Path("atlas.json").read_text())[0]
def check(a,b,low,high):
    (cell,)=[v for v in L if v[0:2]==[a,b]]
    vec=list(map(int,cell[2][1]))
    mid=Q(vec[0],10**15)
    rad=Q(sum(abs(j) for j in vec[1:]),10**15)+Q(cell[3])
    if not Q(low)<mid-rad<=mid+rad<Q(high):raise ValueError('momentum range')
    print(a,b,'exact bounds',mid-rad,mid+rad,'inside',low,high)
for data in [(410,411,'0.736675','0.736684'),(717,719,'0.522667','0.522678')]:
    check(*data)
try:check(410,411,'0.73668','0.736684')
except ValueError as ex:
    if str(ex)!='momentum range':raise
    print('REJECT clipped enclosure')
else:raise ArithmeticError('false acceptance')
