from models import *
import models as md
def dot(x,y):return sum(u*v for u,v in zip(x,y))
def rng(a):return a.rng() if isinstance(a,T) else a
def certify(left,right,coeffs,radius='1e-8',d=4,m=144,o=36):
 t=time.perf_counter()
 err=run(left,right,coeffs,None,len(coeffs[0])-1,m,o)
 Z=run(left,right,coeffs,radius,d,m,o)
 A=[ [Z[i][j] for j in (1,5,6)] for i in [0,3,4]]
 C=M([[x.a[0].mid() for x in row] for row in A]).inv()
 C=[[C[i,j].mid() for j in range(3)] for i in range(3)]
 R=[sum(abs((dot(row,v)-int(i==j)).rng()) for j,v in enumerate(zip(*A))) for i,row in enumerate(C)]
 md.N=len(coeffs[0])-1
 G=[abs(dot(u,err).rng()) for u in C]
 md.N=d
 L=sum(B(int(v))/10**15 for v in coeffs[1])
 print('cell',left,right,'Lend',L.str(8),'Err',*[float(x.upper()) for x in G],'Q',*[float(x.upper()) for x in R],flush=True)
 for g,q in zip(G,R):need(g+q*B(radius)<B(radius)/2,'newton')
 if left==0:
    need(all(abs(sum(B(int(z))*(-1)**i/10**15 for i,z in enumerate(row))-x)<B(radius) for row,x in zip(coeffs,[2,0,md.T0+rad(md.dt)])),'seed')
    inv=M([[x.rng() for x in row] for row in A]).inv()
    D=inv*M([[-Z[i][2].rng()] for i in [0,3,4]])
    dy=Z[2][2].rng()+sum(Z[2][j].rng()*D[i,0] for i,j in enumerate((1,5,6)))
    print('impact slope',dy)
    need(dy>0,'impact derivative')
 else:need(Z[2][0].rng()>0,'impact sign')
 F=Z[0];need(F[6].rng()<0,'time transversal');Q=[[u[i]-u[6]*F[i]/F[6] for i in range(1,5)] for u in Z[1:]]
 # inverse via symplectic transpose, upper block of S Q^-1 S Q
 W=[[sum(Q[2+s][2+i]*Q[s][j]+Q[s][2+i]*Q[2+s][j] for s in range(2)) for j in range(2)] for i in range(2)]
 h=(W[0][0]+W[1][1])/2
 k=(W[0][0]-W[1][1])/2
 e=k*k+W[0][1]*W[1][0]
 # condition -1< h - sqrt(e) < h+sqrt(e)<1
 lo=(1+h)*(1+h)-e;up=(1-h)*(1-h)-e
 low=[a.rng().lower() for a in [e,1+h,1-h,lo,up]]
 # I+M must be invertible even in the unstable region, to pass
 # from exchanged solutions to every nearby labelled solution.
 need(low[3]>0,'minus one exclusion')
 if left>=411 and right<=717:
    need(low[3]>B(1)/2,'unstable interval margin')
 high=up.rng().upper()
 st='stable' if all(x>0 for x in low) else ('unstable' if high<0 else 'open')
 if st=='open':
    need(all(x>0 for x in low[:4]),'crossing')
    def block(i,j):return (Q[i][j]*Q[i+1][j+1]-Q[i+1][j]*Q[i][j+1]).rng()
    need(abs(block(0,2))>0 and any(abs(Q[i][j].rng())>0 for i in [2,3] for j in [0,1]),'Jordan')
    print('nonsemisimple at any +1',block(0,2),flush=True)
 print('test',st,*[float(v) for v in low],float(high),'seconds',round(time.perf_counter()-t,3),flush=True)
 return st
