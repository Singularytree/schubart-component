from models import *
import models as md
from flow import Node,ints
from ecc import field as high
from panels import dot
def graph():
 old=ops[:]
 ops[:]=[[0,0,0]]*4
 g=ints([a.i for a in high([Node(i) for i in range(13)])])
 p=ints(sum(ops[4:],[]));n=len(ops)+9
 ops[:]=old
 return n,p,g
nodes,prog,rr=graph()
def norm(u,v):return (abs(u).upper()**2+abs(v).upper()**2).sqrt()
def lb(u,v):return (abs(u).lower()**2+abs(v).lower()**2).sqrt()
def step(Z,Q,h,N,K,order,idx):
 U=[s.v[0].rng() for s in Z]
 x,y,c,d,a,b,p,z=U[:8]
 q=abs(Q.v[0].rng()).upper()
 du,dc,da,dp=map(B,['.11','.18','.055','.09'])
 R=lb(x,y);X=norm(x,y);C=norm(c,d);A=norm(a,b);P=norm(p,z)
 E=da+q*q*du/2
 def force(r,e):
    need(r>2*e,('distance',idx,r,e))
    return (r+e)/(r-e)**3
 F=force(R,du)
 f=sum(force(lb(a+t*Q.v[0].rng()**2*x/2,b+t*Q.v[0].rng()**2*y/2),E) for t in (1,-1))
 r=norm(a+Q.v[0].rng()**2*x/2,b+Q.v[0].rng()**2*y/2)+E
 lim=[2*(C+dc),F+q**4*f/2,3*q**3*(P+dp)/2,q**3*f]
 limits=[du,dc,da,dp]
 R0=min((l-B('.002'))/(r*s+B('1e-15')) for l,s in zip(limits,lim)).lower()*B('.98')
 for s,l in zip(lim,limits):need(B('.002')+R0*r*s<l,'tube')
 need(max(X,C,A,P)<4 and R-du>B('.5') and lb(a,b)-da>B('.5') and f<12 and r<3 and q<1 and R0<1,'size')
 need(all(abs(v)<100 for v in U[8:]),'extra')
 hr=h.v[0].rng()
 need(0<hr<R0,('step',idx,hr,R0))
 eps=(B('.001')/(1+max([abs(g.rng()).upper() for v in Z for g in v.v[1:]]+[0]))).lower()
 z=hr.upper()/R0;err=10**8*z**order/(1-z);errors=[rad(err)]+[rad(err/eps)]*(K-1)
 data=(ct.c_double*(2*14*K*(N+1)))(*(d for qq in Z+[Q,h] for j in qq.v for s in j.a for d in get(s)))
 rc=seg(data,N,K,order,nodes,12,prog,rr)
 need(rc==0,('segment',idx,rc))
 it=iter(data)
 def row(j):
    U=[B(next(it))+rad(B(next(it))) for i in range(N+1)]
    U[0]+=errors[j]
    return T(U)
 return [J(*split([row(j) for j in range(K)])) for i in range(12)]
def det(M):
 if len(M)==1:return M[0][0]
 return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in M[1:]]) for i,x in enumerate(M[0]))
def spectrum(left,right,coeffs,radius,deg,m,order):
 N=md.N=deg;K=md.K=5
 def model(z):
    p=[B(int(j))/10**15 for j in z]
    p[0]+=rad(B(radius))
    return T(p[:N]+[p[N]+rad(sum(map(abs,p[N+1:])))])
 u,v,t=map(model,coeffs)
 q=T([B(left+right)/2000,B(right-left)/2000])
 zero=tm(0);one=tm(1);Q=jet(q)
 e=-u;p=-v;s=(1+q*q*q*q/4).rsqrt()
 da=(1+3*q*q*q*p*e/2+q*q*q*q*q*q*s*s*s/2)
 db=(-3*q*q*p*p/2+2*q*q*s*s*s)
 de=2*e+3*q*q*q*p/2
 ea=-da/de;eb=-db/de
 alpha=2*u*u-4*u*ea;beta=-4*u*eb
 a=J(one,[one/alpha,-beta/alpha,zero,zero]);b=J(one,[zero,one,zero,zero])
 c=J(zero,[zero,zero,one/(2*u),zero]);g=J(zero,[zero,zero,zero,one])
 y=J(e)+ea*(a-1)+eb*(b-1)
 w=(J(p)+q*(a*y-e))/b
 Z=list(map(jet,[a,0,c,y,0,b,w,g,0,0,0,0]))
 h=jet(t/m)
 for i in range(m):Z=step(Z,Q,h,N,K,order,i)
 W=[v.v[0] for v in Z]
 Vd=high(W+[q])
 x,y,c,d,a,b=Z[:6]
 F=x*b-y*a
 eta=Vd[0]*W[5]+W[0]*Vd[5]-Vd[1]*W[4]-W[1]*Vd[4]
 need((x*a+y*b).v[0].rng()<0 and eta.rng()<0,'collinear')
 D=[[Z[i].v[j]-Vd[i]*F.v[j]/eta for j in range(1,5)] for i in range(8,12)]
 L=[[-v for v in D[1]],D[2],D[0],D[3]]
 A=[[x*q*q*q for x in row] for row in L]
 A[0][2]-=1;A[1][1]+=1;A[2][0]+=1;A[3][3]+=1
 # rows divisible by q^3: A row0, B row1, C row3, D row2
 def sd(i,j,k):
    U=[v[j:j+2] for v in A[i:i+2]]
    U[k-i]=L[k][j:j+2]
    return det(U)
 tests=[sd(0,0,0)*sd(2,2,2),sd(0,2,1)*sd(2,0,3),-det([[(-v if i>=2 and j<2 else v) for j,v in enumerate(row)] for i,row in enumerate(A)]),det(A)]
 print('spectrum',left,right,*[x.rng().str(3) for x in tests],flush=True)
 for x in tests:need(x.rng()>0,'sign')
