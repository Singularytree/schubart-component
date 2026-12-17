from flint import arb as B,acb as C,arb_mat as M, acb_mat as CM,ctx
import ctypes as ct,itertools,math,time
from pathlib import Path
ctx.prec=220
def need(test,label):
 if not test:raise ValueError(label)
def rad(x):return B(0,B(x).upper())
v0=B('0.41431772726894094534582758243574423609759')
T0=B('1.17699439663884136865080905366055444445446')
dv=B('1e-28');dt=B('1e-25')
def field(U):
 x,y,u,v,a,b,c,d,H=U
 xx=x*x;yy=y*y;xy=x*y
 s=xx+yy
 f=g=l=None
 for signed in (1,-1):
    m=a+(xx-yy)/2 if signed==1 else a-(xx-yy)/2
    n=b+xy if signed==1 else b-xy
    w=(m*m+n*n).rsqrt()
    w3=w*w*w
    if signed==1: f=w;g=m*w3;l=n*w3
    else:
        f=f+w;j=m*w3;k=n*w3
 h=H+f-(c*c+d*d)*3/4
 return [u/2,v/2,x*h*2+s*(x*(j-g)+y*(k-l)),y*h*2+s*(x*(k-l)-y*(j-g)),c*s*3/2,d*s*3/2,-s*(j+g),-s*(l+k)]
ops=[]
class Node:
 def __init__(self,i):self.i=i
 def act(self,k,t=None):
    ops.append([k,self.i,t.i if t is not None else 0]);return Node(8+len(ops))
 def __add__(self,t):return self.act(0,t)
 def __sub__(self,t):return self.act(1,t)
 def __neg__(self):return self-self-self
 def __mul__(self,t):
    if t==2:return self+self
    if t==3:return self+self+self
    return self.act(2,t)
 def __truediv__(self,t):
    need(t in (2,4),'div');return self.act(3) if t==2 else (self/2)/2
 def rsqrt(self):return self.act(4)
def ints(z):return (ct.c_int*len(z))(*z)
rhs=ints([a.i for a in field([Node(i) for i in range(9)])]);code=ints(sum(ops,[]))
def mon(d,k):return [z for r in range(k+1) for z in itertools.combinations_with_replacement(range(d),r)]
def tup(x,y):return tuple(sorted(x+y))
def enc(a):
 s=a.str(64,radius=True,more=True)
 # Arb's printed hull is an enclosure. Also verify the round trip in Python.
 need(B(s).contains(a),'serialization')
 return s
def norm(a,b):return (abs(a).upper()**2+abs(b).upper()**2).sqrt()
def box(Z,H):
 x,y,u,v,a,b,c,d=[z[0] for z in Z]
 X=norm(x,y);Y=norm(u,v);A=norm(a,b);P=norm(c,d)
 R=B(1)/40;dx=B('.05');dy=B('.45');da=B('.05');dp=B('.12')
 Bx=X+2*dx;Bp=P+dp
 D=da+X*dx+dx**2
 F=G=B(0)
 for t in (1,-1):
    r=abs(a+t*(x*x-y*y)/2).lower()
    need(r>2*D,'pair')
    G+=1/(r-D);F+=(r+D)/(r-D)**3
 # vector norms Euclidean over complex entries
 lim=[(Y+dy)/2,2*(X+dx)*(abs(H)+G+3*Bp**2/4)+(X+dx)**2*Bx*F,3*Bp*(X+dx)**2/2,(X+dx)**2*F]
 for m,l in zip(lim,[dx,dy,da,dp]):need(B('.002')+R*m<l,('tube',m,l))
 need(max(X,Y,A,P)<4 and u+dy<0,'size/monotonicity')
 return R
lib=ct.CDLL(str(Path('kernel.so').resolve()))
adv=lib.advance
adv.argtypes=[ct.c_char_p]+[ct.c_int]*4+[ct.POINTER(ct.c_int)]*3
adv.restype=ct.c_char_p
def flow(Z,H,T,mons,m,N,inspect=None):
 n=len(mons)
 p=[[mons.index(tup(x,y)),i,j] for i,x in enumerate(mons) for j,y in enumerate(mons) if tup(x,y) in mons]
 parts=ints(sum(p,[])+list(map(len,mons)))
 h=T/m
 for k in range(m):
    R=box(Z,H)
    need(0<h<R,'time')
    eps=(B('.001')/(1+max(sum(abs(z) for z in v[1:]) for v in Z))).lower()
    need(eps>0,'eps')
    e=5*(h/R)**N/(1-h/R)
    errs=[rad(e/eps**j) for j in range(len(mons[-1])+1)]
    params=[h]+sum(Z,[])+[H]+[B(0)]*(n-1)
    raw='\n'.join(map(enc,params)).encode()
    o=adv(raw,N,n,9+len(ops),len(p),parts,code,rhs).decode().splitlines()
    need(len(o)==8*n,'output length')
    Z=[[B(o[i*n+j])+errs[len(a)] for j,a in enumerate(mons)] for i in range(8)]
    if inspect:inspect(k+1,Z)
 return Z
def initial(v):return [B(1),B(0),-3*v,B(0),B('1.5'),B(0),v,B(0)]
def energy(v):return 3*v*v-B('2.5')
def shoot(v,T,m=230,N=54):
 z=flow([[t] for t in initial(v)],energy(v),T,[()],m,N)
 return [u[0] for u in z]
def root():
 # X(t,v) strictly decreasing. On X=0 solve for P=0 by IVT.
 for s in [-1,1]:
    z=shoot(v0+rad(dv),T0+s*dt)
    print('time side',s,z[0]);need(s*z[0]<0,'time face')
    z=shoot(v0+s*dv,T0)
    need(abs(z[0])<dt,'small X');box([[q] for q in z],energy(v0+s*dv))
    need(z[4]>B('1.6') and abs(z[2])<3,'short time guard')
    z[6]+=rad(100*dt**3)
    print('speed side',s,z[6]);need(s*z[6]>0,'speed face')
 print('PASS Schubart')
if __name__=='__main__':root()
