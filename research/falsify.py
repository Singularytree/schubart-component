"""Negative controls applied directly to the mathematical checks after the digest stage."""
from pathlib import Path
import copy,json
from join import connect
from panels import certify
L,R=json.loads(Path('atlas.json').read_text())
def reject(fn,label):
 try:fn()
 except ValueError as ex:
    if str(ex)!=label:raise
    print('REJECT',label,flush=True)
 else:raise ArithmeticError('false acceptance')
bad=copy.deepcopy(L);bad.pop(1)
reject(lambda:connect(bad,R),'mesh')
bad=copy.deepcopy(L[0])
bad[2][0][0]=str(int(bad[2][0][0])+10**10)
reject(lambda:certify(*bad[:-1]),'newton')
