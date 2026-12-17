"""Cross-check by stopping at the collision section and reversing the arc."""
from flow import initial,energy,mon,flow,need,v0,dv,T0,dt,rad,ctx,B,M
from section import J,poly,var,start,shift
from twist import twist,read
import time,resource
def lin(Q):
 return M([[p[(j,)] for j in range(4)] for p in Q])
def mv(A,Q):return [sum((Q[j]*A[i,j] for j in range(4)),poly(0)) for i in range(4)]
def check():
 # local coordinates on x=0, rotate the outer Jacobi vector to the real axis
 # Need X expressed in the new frame (rotation by HALF the physical angle).
 t=time.perf_counter()
 d=mon(4,3)
 z=flow([[f[k] for k in d] for f in start()],energy(v0+rad(dv)),T0+rad(dt),d,169,48)
 a=[J(dict(zip(d,row))) for row in z]
 for i in (0,1,3,5,6,7):need(a[i][()].contains(0),'midpoint')
 need(a[2][()].contains(-2),'collision momentum')
 a=[q.zero()+w for q,w in zip(a,[0,0,-2,0,a[4][()],0,0,0])]
 # The condition is Re(exp(-i arg(R)/2) X) = 0.
 x,y,u,v,r,b,p,c=shift(a)
 R=(r*r+b*b).sqrt()
 co=((1+r/R)/2).sqrt();si=b/(2*R*co)
 F=x*co+y*si
 A=[R.zero(),y*co-x*si,(p*r+c*b)/R,v*co-u*si]
 V=list(map(var,range(4)));h=poly(0)
 for k in range(1,4):h=h+F.at(V+[poly(0),h]).degree(k) # derivative is -1
 Q=[w.at(V+[poly(0),h]).zero() for w in A]
 # Q maps launch section to regularized midsection. Under time reversal
 # with Levi-Civita sign change, radial P and transverse X flip.
 W=[Q[0],-Q[1],-Q[2],Q[3]]
 Ainv=lin(Q).inv()
 H=mv(Ainv,[w.degree(1) for w in W])
 for k in (2,3):
    err=[(w-q.at(H)).degree(k) for q,w in zip(Q,W)]
    H=[x+y for x,y in zip(H,mv(Ainv,err))]
 # At launch: reverse momentum, swap extremes, turn by pi.
 G=[H[0],-H[1],-H[2],H[3]]
 print('reversal linear',lin(G))
 for f,g in zip(read(),G):
    for k in d:need(f[k].overlaps(g[k]),('disjoint coefficient',k,f[k],g[k]))
 print('All 140 coefficients overlap')
 twist(G)
 print('PASS reversal',time.perf_counter()-t,'seconds',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'KiB')
if __name__=='__main__':check()
