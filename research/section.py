from flow import *
from math import prod
def poly(x):return x if isinstance(x,J) else J({():B(x) if isinstance(x,int) else x})
class J:
 def __init__(self,z):self.z=z
 def __getitem__(self,m):return self.z.get(m,B(0))
 def __add__(self,w):
    r=self.z.copy()
    for m,t in poly(w).z.items():r[m]=r.get(m,0)+t
    return J(r)
 __radd__=__add__
 def __neg__(self):return J({m:-x for m,x in self.z.items()})
 def __sub__(self,w):return self+-poly(w)
 def __rsub__(self,w):return -self+w
 def __mul__(self,w):
    r={}
    for m,z in self.z.items():
        for n,t in poly(w).z.items():
            if len(m)+len(n)<=3:
                a=tup(m,n);r[a]=r.get(a,0)+z*t
    return J(r)
 __rmul__=__mul__
 def inv(self):
    a=1/self[()];b=self.zero()*a
    return (1-b+b*b-b*b*b)*a
 def __truediv__(self,w):return self*poly(w).inv()
 def __rtruediv__(self,w):return self.inv()*w
 def zero(self):return J({m:x for m,x in self.z.items() if m})
 def sqrt(self):
    a=self[()];b=self.zero()*(1/a)
    return (1+b/2-b*b/8+b*b*b/16)*a.sqrt()
 def rsqrt(self):return self.sqrt().inv()
 def degree(self,k):return J({m:x for m,x in self.z.items() if len(m)==k})
 def at(self,L):return sum((prod(L[i] for i in m)*x for m,x in self.z.items()),poly(0))
def var(i):return J({(i,):B(1)})
speed=v0+rad(dv);H=energy(speed);T=T0+rad(dt)
def start():
 a,b,c,g,L=[var(i) for i in range(5)]
 a=a+2
 # solve f < 0
 f=poly(-2*speed)
 for k in range(1,4):
    e=(L+b*f)/a
    residual=c*c+e*e+(f*f+g*g)*3/4-1/a-2*(a*a/4+b*b).rsqrt()-H
    f=f+residual.degree(k)/(3*speed)
 e=(L+b*f)/a
 x=((a/2+(a*a/4+b*b).sqrt())/2).sqrt();y=b/(x*2)
 px=c/2+f*3/4;py=e/2+g*3/4
 return [x,y,2*(x*px+y*py),2*(x*py-y*px),a*3/4,-b/2,c-f/2,e-g/2]
def shift(Z):
 U=Z
 for k in range(3):
    inc=field(U+[poly(H)])
    U=[v+J({m+(5,):x/(1+m.count(5)) for m,x in j.z.items() if len(m)<3}) for v,j in zip(Z,inc)]
 return U
def simplify(U):
 x,y,u,v,a,b,c,d=U
 s=x*x+y*y
 px=(x*u-y*v)/(2*s);py=(x*v+y*u)/(2*s)
 D=a+(x*x-y*y)/2;E=b+x*y
 r=3*(x*x-y*y)/4-a/2;t=3*x*y/2-b/2
 F=D*r+E*t
 R=(D*D+E*E).sqrt()
 return F,[R-2,(E*r-D*t)/R,(D*(c*3/4+px/2)+E*(d*3/4+py/2))/R,(E*(px-c/2)-D*(py-d/2))/R]
def final(Z):
 base=initial(speed);base[0]=-B(1);base[6]=-speed
 for z,w in zip(Z,base):need(z[()].overlaps(w),'closure')
 U=shift([z.zero()+w for z,w in zip(Z,base)])
 F,G=simplify(U)
 need(F[(5,)]>0,'transverse')
 ids=list(map(var,range(5)));dh=poly(0)
 for k in range(1,4):
    dh=dh-F.at(ids+[dh]).degree(k)/F[(5,)]
 global angle
 x,y,_,_,_,b,_,_=U
 angle=(b+x*y).at(ids+[dh])/2
 return [j.at(ids+[dh]).zero() for j in G]
def transport(d,k,m,N):
 mons=mon(d,k)
 # no L mixed terms are needed for twist
 if d==5:mons=[t for t in mons if len(t)<2 or 4 not in t]
 rows=[[z[j] for j in mons] for z in start()]
 def check(i,z):
    if i==m:
        global mid
        mid=J(dict(zip(mons,z[1])))
        print('midpoint',z[0][0],z[6][0],flush=True)
    if i%50==0:print('step',i,'time',round(time.perf_counter()-t0,3),flush=True)
 t0=time.perf_counter()
 Z=flow(rows,H,2*T,mons,2*m,N,check)
 return final([J(dict(zip(mons,row))) for row in Z])
def stats(G):
 A=M([[z[(i,)] for i in range(4)] for z in G])
 ctx.dps=15
 print('half',A)
 print('det',A.det())
 need(A.det().contains(1),'det')
 u=(M([[int(i==j) for j in range(4)] for i in range(4)])-A).solve(M([[z[(4,)]] for z in G]))
 impact=mid[(4,)]+sum(mid[(i,)]*u[i,0] for i in range(4))
 print('impact',impact)
 need(B('.345')<impact<B('.346'),'impact')
 omega=angle[(4,)]+sum(angle[(i,)]*u[i,0] for i in range(4))
 print('reconstruction angle derivative',omega)
 need(B('.0814')<omega<B('.0815'),'angle')
 ctx.prec=220
 return A
if __name__=='__main__':stats(transport(5,1,160,40))
