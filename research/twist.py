from section import *
def read():
 data=json.loads(Path('return.json').read_text())
 need(len(data)==4 and all(len(row)==35 for row in data),'input')
 return [J(dict(zip(mon(4,3),map(B,row)))) for row in data]
def twist(G):
 A=M([[z[(i,)] for i in range(4)] for z in G])
 for i,j in itertools.product(range(4),repeat=2):
    if i%2!=j%2:need(A[i,j].contains(0),'symmetry')
 roots=[];V=CM(4,4)
 for i in range(2):
    c=(A[i,i]+A[i+2,i+2])/2
    need(-1<c<1 and A[i,i+2]>0,'simple')
    u=C(c,(1-c*c).sqrt())
    print('half trace',2*c,'full trace',4*c*c-2)
    for j,w in enumerate([u,u.conjugate()]):
        V[i,2*i+j]=1;V[i+2,2*i+j]=(w-A[i,i])/A[i,i+2]
        roots.append(w)
 for p in (1,2):
    margin=min(abs(roots[0]**(p*i)*roots[2]**(p*j)-1).lower() for i in range(-4,5) for j in range(-4,5) if 0<abs(i)+abs(j)<=4)
    print('nonresonance lower bound',p,margin)
    need(margin>B('0.020' if p==1 else '0.042'),'resonance')
 def mv(m,x):return [sum((x[j]*m[i,j] for j in range(4)),poly(0)) for i in range(4)]
 ids=list(map(var,range(4)))
 X=mv(V,ids)
 F=mv(V.inv(),[f.at(X) for f in G])
 h=[J({m:t/(prod(roots[k] for k in m)-roots[i]) for m,t in f.degree(2).z.items()}) for i,f in enumerate(F)]
 b=[f.at([x+y for x,y in zip(ids,h)]).degree(3) for f in F]
 R=CM([[b[i][tuple(sorted((i,j,j+1)))]/roots[i] for j in [0,2]] for i in [0,2]])
 print('divided cubic',R)
 need(all(z.real.contains(0) for z in R.entries()),'reality')
 W=M([[R[i,j].imag for j in [0,1]] for i in [0,1]])
 t=W[0,1]/V[3,2].imag;u=W[1,0]/V[2,0].imag
 need(t.overlaps(u),'Hessian symmetry')
 print('cross ratios',t,u)
 print('twist determinant',W.det())
 need(abs(W.det())>B('.00001'),'twist')
 return W
import json
if __name__=='__main__':twist(read())
