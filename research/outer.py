from models import *
import models as md
from flow import Node,ints
from highfield import field as high
from panels import dot
# Add one input to graph without changing node numbering for earlier solver
def graph():
 old=ops[:]
 ops[:]=[[0,0,0]]
 g=ints([a.i for a in high([Node(i) for i in range(10)])])
 p=ints(sum(ops[1:],[]));n=len(ops)+9
 ops[:]=old
 return n,p,g
nodes,prog,rr=graph()
def norm(u,v):return (abs(u).upper()**2+abs(v).upper()**2).sqrt()
def lb(u,v):return (abs(u).lower()**2+abs(v).lower()**2).sqrt()
def step(Z,Q,h,N,K,order,idx):
 U=[s.v[0].rng() for s in Z]
 x,y,c,d,a,b,p,z,w=U
 q=abs(Q.v[0].rng()).upper()
 du,dc,da,dp,dw=map(B,['.11','.18','.055','.09','1.2'])
 R=lb(x,y);X=norm(x,y);C=norm(c,d);A=norm(a,b);P=norm(p,z)
 E=da+q*q*du/2
 def force(r,e):
    need(r>2*e,('distance',idx,r,e))
    return (r+e)/(r-e)**3
 F=force(R,du)
 f=sum(force(lb(a+t*Q.v[0].rng()**2*x/2,b+t*Q.v[0].rng()**2*y/2),E) for t in (1,-1))
 r=norm(a+Q.v[0].rng()**2*x/2,b+Q.v[0].rng()**2*y/2)+E
 lim=[2*(C+dc),F+q**4*f/2,3*q**3*(P+dp)/2,q**3*f,3*(P+dp)**2/2+(A+da)*f]
 limits=[du,dc,da,dp,dw]
 R=min((l-B('.002'))/(r*s+B('1e-15')) for l,s in zip(limits,lim)).lower()*B('.98')
 for s,l in zip(lim,limits):need(B('.002')+R*r*s<l,'tube')
 need(lb(a,b)>2*da and max(X,C,A,P,abs(w))<4,'size')
 hr=h.v[0].rng()
 need(0<hr<R,('step',idx,hr,R))
 eps=(B('.001')/(1+max([abs(g.rng()).upper() for v in Z for g in v.v[1:]]+[0]))).lower()
 z=hr.upper()/R;err=6*z**order/(1-z);errors=[rad(err)]+[rad(err/eps)]*(K-1)
 data=(ct.c_double*(2*11*K*(N+1)))(*(d for qq in Z+[Q,h] for j in qq.v for s in j.a for d in get(s)))
 rc=seg(data,N,K,order,nodes,9,prog,rr)
 need(rc==0,('segment',idx,rc))
 it=iter(data)
 def row(j):
    U=[B(next(it))+rad(B(next(it))) for i in range(N+1)]
    U[0]+=errors[j]
    return T(U)
 return [J(*split([row(j) for j in range(K)])) for i in range(9)]
def march(left,right,coeffs,radius,deg,m,order):
 N=md.N=deg;K=md.K=3 if radius is not None else 1
 Bnd=rad(B(radius)) if K>1 else B(0)
 def model(z):
    p=[B(int(j))/10**15 for j in z]
    p[0]+=Bnd
    return T(p[:N]+[p[N]+rad(sum(map(abs,p[N+1:])))])
 u,v,t=map(model,coeffs)
 q=jet(T([B(left+right)/2000,B(right-left)/2000]))
 need(u.rng()>0 and v.rng()>0 and (-1+u.rng()**2+3*q.v[0].rng()**2*v.rng()**2/4-2*q.v[0].rng()**2/(1+q.v[0].rng()**4/4).sqrt())<0,'energy')
 U,V=[J(z,[tm(int(i==j)) for j in range(K-1)]) for i,z in enumerate([u,v])]
 Z=list(map(jet,[1,0,0,-U,0,1,-V,0,0]))
 h=jet(t/m)
 for i in range(m):Z=step(Z,q,h,N,K,order,i)
 def target(Z):
    x,y,c,d,a,b,p,z,w=Z
    return [x*b-y*a,x*c+y*d,w]
 D=target(Z)
 if K==1:return [f.v[0] for f in D]
 md.K=2
 W=[v.v[0] for v in Z]
 Vd=high(W+[q.v[0]])
 Y=target([J(z,[w]) for z,w in zip(W,Vd)])
 md.K=K
 return [z.v+[w.v[1]] for z,w in zip(D,Y)]
def panel(left,right,coeffs,radius='1e-6',d=4,m=155,o=35):
 t=time.perf_counter()
 err=march(left,right,coeffs,None,len(coeffs[0])-1,m,o)
 Z=march(left,right,coeffs,radius,d,m,o)
 A=[row[1:] for row in Z]
 C=M([[x.a[0].mid() for x in row] for row in A]).inv()
 C=[[C[i,j].mid() for j in range(3)] for i in range(3)]
 R=[sum(abs((dot(row,v)-int(i==j)).rng()) for j,v in enumerate(zip(*A))) for i,row in enumerate(C)]
 md.N=len(coeffs[0])-1
 G=[abs(dot(u,err).rng()) for u in C]
 print('outer',left,right,'err',max(G).str(4),'q',max(R).str(4),'s',round(time.perf_counter()-t,3),flush=True)
 for g,q in zip(G,R):need(g+q*B(radius)<B(radius)/2,'newton')
