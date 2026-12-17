from flint import arb as B,arb_mat as M,ctx
import ctypes as ct,math,json,sys,time
from pathlib import Path
from flow import code,rhs,ops,need,rad,energy,v0,dv,field
ctx.prec=106
from flow import T0,dt
H=energy(v0+rad(dv))
def coef(x):return x if isinstance(x,B) else B(x)
def tm(x):return x if isinstance(x,T) else T([coef(x)])
def fill(a):return a+[B(0)]*(N+1-len(a))
class T:
 def __init__(self,a):self.a=fill(a)
 def rng(self):return self.a[0]+rad(sum(map(abs,self.a[1:])))
 def __neg__(self):return T([-x for x in self.a])
 def __add__(self,b):
    if isinstance(b,J):return NotImplemented
    return T([x+y for x,y in zip(self.a,tm(b).a)])
 __radd__=__add__
 def __sub__(self,b):return self+(-b)
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
    if isinstance(b,J):return NotImplemented
    if not isinstance(b,T):return T([x*b for x in self.a])
    z=fill([])
    for i,x in enumerate(self.a):
        for j,y in enumerate(b.a):
            if i+j>N:z[N]+=rad(abs(x*y))
            else:z[i+j]+=x*y
    return T(z)
 __rmul__=__mul__
 def inv(self,sq=False):
    a=self.a;v=[a[0].rsqrt() if sq else 1/a[0]]
    for j in range(1,N):
        v.append(-sum(a[i]*v[j-i]*(2*j-i if sq else j) for i in range(1,j+1))/(a[0]*(2*j if sq else j)))
    p=T(v);r=self.rng()
    z=-(p*p*self if sq else p*self).a[N]/r
    p.a[N]=z/(p.rng()+r.rsqrt()) if sq else z
    return p
 def sqrt(self):return self*self.inv(True)
 def rsqrt(self):return self.inv(True)
 def __truediv__(self,b):return self*tm(b).inv() if isinstance(b,T) else self*(1/coef(b))
 def __rtruediv__(self,b):return self.inv()*b
def jet(x):return x if isinstance(x,J) else J(tm(x))
class J:
 def __init__(self,v,ds=None):self.v=[v]+([tm(0)]*(K-1) if ds==None else ds)
 def __neg__(self):return J(*split([-x for x in self.v]))
 def __add__(self,b):return J(*split([x+y for x,y in zip(self.v,jet(b).v)]))
 __radd__=__add__
 def __sub__(self,b):return self+(-b)
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
    if not isinstance(b,J):return J(*split([x*b for x in self.v]))
    x,y=self.v,b.v
    z=J(x[0]*y[0],[p*y[0]+q*x[0] for p,q in zip(x[1:],y[1:])])
    if K==4:z.v[3]+=x[1]*y[1]
    return z
 __rmul__=__mul__
 def inv(self):
    a=self.v[0].inv()
    z=J(a,[-a*a*x for x in self.v[1:]])
    if K==4:z.v[3]+=a*a*a*self.v[1]*self.v[1]
    return z
 def sqrt(self):
    a=self.v[0].inv(True)
    z=J(a*self.v[0],[x*a/2 for x in self.v[1:]])
    if K==4:z.v[3]-=a*a*a*self.v[1]*self.v[1]/8
    return z
 def __truediv__(self,b):return self*jet(b).inv() if isinstance(b,J) else self*(1/coef(b))
 def __rtruediv__(self,b):return self.inv()*b
def split(u):return u[0],u[1:]
def start(a,b,c,g,L):
 A=(b/a)*(b/a)+B(3)/4;k=b*L/(a*a)
 U=c*c+(L/a)*(L/a)+3*g*g/4-H-1/a-2/(a*a/4+b*b).sqrt()
 need(a.v[0].rng()>0 and (k*k-A*U).v[0].rng()>0,'regular energy')
 f=(-k-(k*k-A*U).sqrt())/A
 e=(L+b*f)/a
 x=((a/2+(a*a/4+b*b).sqrt())/2).sqrt();y=b/(x*2)
 px=c/2+f*3/4;py=e/2+g*3/4
 return [x,y,2*(x*px+y*py),2*(x*py-y*px),a*3/4,-b/2,c-f/2,e-g/2]
def output(Z):
 x,y,u,v,a,b,c,d=Z
 r=(a*a+b*b).sqrt();co=((1+a/r)/2).sqrt();si=b/(2*r*co)
 return [x*co+y*si,r,y*co-x*si,(a*c+b*d)/r,v*co-u*si]
def get(s):
 m=float(s.mid());w=float(abs(s-B(m)).upper())
 need(math.isfinite(m) and math.isfinite(w),'finite')
 w=math.nextafter(w,math.inf)
 need(abs(s-B(m)).upper()<=B(w),'transfer')
 return m,w
seg=ct.CDLL(str(Path('box.so').resolve())).segment
seg.argtypes=[ct.POINTER(ct.c_double),ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.c_int,ct.POINTER(ct.c_int),ct.POINTER(ct.c_int)]
seg.restype=ct.c_int
def step(Z,h,order,idx):
 # use interval bounds on real starts 
 U=[q.v[0].rng() for q in Z]
 x,y,u,v,a,b,c,d=U
 def norm(x,y):return (abs(x).upper()**2+abs(y).upper()**2).sqrt()
 X=norm(x,y);Y=norm(u,v);A=norm(a,b);P=norm(c,d)
 dx=B('.05');dy=B('.45');da=B('.05');dp=B('.12')
 Bx=X+2*dx;Bp=P+dp
 D=da+X*dx+dx**2
 F=G=B(0)
 for t in (1,-1):
    r=(abs(a+t*(x*x-y*y)/2).lower()**2+abs(b+t*x*y).lower()**2).sqrt()
    need(r>2*D,('pair',idx,r,D))
    G+=1/(r-D);F+=(r+D)/(r-D)**3
 lim=[(Y+dy)/2,2*(X+dx)*(abs(H)+G+3*Bp**2/4)+(X+dx)**2*Bx*F,3*Bp*(X+dx)**2/2,(X+dx)**2*F]
 if K>1:checkarc(U,idx,dx,dy,da,dp)
 R=min((l-B('.002'))/(z+B('1e-20')) for l,z in zip([dx,dy,da,dp],lim)).lower()*B('.98')
 for m,l in zip(lim,[dx,dy,da,dp]):need(B('.002')+R*m<l,'tube')
 need(max(X,Y,A,P)<5,('size',idx,U))
 hr=h.v[0].rng()
 need(0<hr<R,('step',idx,hr,R))
 eps=(B('.001')/(1+max([abs(g.rng()).upper() for q in Z for g in q.v[1:]]+[0]))).lower()
 top=hr.upper()
 if K==4:
    eps=eps/2
    top+=eps*abs(h.v[1].rng()).upper()
    need(top<R,'jet step')
 z=top/R;err=6*z**order/(1-z);errors=[rad(err)]+[rad(err/eps)]*(K-1)
 if K==4:errors[3]=rad(err/(eps*eps))
 data=(ct.c_double*(2*10*K*(N+1)))(*(d for q in Z+[jet(H),h] for j in q.v for s in j.a for d in get(s)))
 rc=seg(data,N,K,order,len(ops)+9,8,code,rhs)
 need(rc==0,('segment',idx,rc))
 it=iter(data)
 def row(j):
    A=[B(next(it))+rad(B(next(it))) for i in range(N+1)]
    A[0]+=errors[j]
    return T(A)
 return [J(*split([row(j) for j in range(K)])) for i in range(8)]
def run(left,right,coeffs,radius,deg,m,order):
 global N,K
 N=deg;K=6 if radius is not None else 1
 Bnd=rad(B(radius)) if K>1 else B(0)
 def model(z):
    p=[B(int(j))/10**15 for j in z]
    p[0]+=Bnd
    return T(p[:N]+[p[N]+rad(sum(map(abs,p[N+1:])))])
 a,L,t=map(model,coeffs)
 b=T([B(left+right)/2000,B(right-left)/2000])
 U=[J(z,[tm(int(i==j)) for j in range(K-1)]) for i,z in enumerate([a,b,tm(0),tm(0),L])]
 Z=start(*U)
 h=jet(t/m)
 for i in range(m):Z=step(Z,h,order,i)
 Y=output(Z)
 if K==1:return [Y[i].v[0] for i in [0,3,4]]
 K=2
 V=[z.v[0] for z in Z]
 Vd=field(V+[tm(H)])
 Jt=output([J(z,[w]) for z,w in zip(V,Vd)])
 K=6
 return [z.v+[w.v[1]] for z,w in zip(Y,Jt)]
def checkarc(U,idx,dx,dy,da,dp):
 x,y,u,v,a,b,c,d=[v+rad(r) for v,r in zip(U,[dx,dx,dy,dy,da,da,dp,dp])]
 # ensure positive half-frame and prove that every zero of X in that frame is decreasing
 need(a>0,('frame',idx))
 r2=a*a+b*b
 R=a+r2.sqrt()
 w=b/R
 if not (x+w*y).contains(0):return
 rate=3*(a*d-b*c)*(x*x+y*y)/(2*r2)
 need(u+w*v+rate*y*(1+w*w)<0,('monotonicity',idx))
