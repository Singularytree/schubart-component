import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
v0=.414317727268940945
H=3*v0*v0-2.5
def state(a,b,c,g,L):
 A=.75+(b/a)**2;k=b*L/a**2
 f=(-k-np.sqrt(k**2-A*(c*c+(L/a)**2+.75*g*g-H-1/a-2/np.sqrt((a/2)**2+b*b))))/A
 e=(L+b*f)/a
 x=np.sqrt((a/2+np.sqrt((a/2)**2+b*b))/2);y=b/(2*x)
 px=c/2+f*3/4;py=e/2+g*3/4
 return [x,y,2*(x*px+y*py),2*(x*py-y*px),a*3/4,-b/2,c-f/2,e-g/2]
def ode(t,Y):
 x,y,u,v,a,b,c,d=Y
 g=0;h=H-.75*(c*c+d*d)
 g=np.zeros(2,dtype=Y.dtype);j=g.copy()
 for s in (-1,1):
    m=a+s*(x*x-y*y)/2;n=b+s*x*y
    z=(m*m+n*n)**(-.5)
    h+=z
    F=np.array([m,n])*z**3;g+=F;j-=s*F
 U=x*x+y*y
 return np.array([u/2,v/2,2*x*h+U*(x*j[0]+y*j[1]),2*y*h+U*(x*j[1]-y*j[0]),1.5*U*c,1.5*U*d,-U*g[0],-U*g[1]])
def final(a,b,c,g,L,T):
 z=state(a,b,c,g,L)
 s=solve_ivp(ode,[0,T.real],z,method='DOP853',rtol=3e-14,atol=2e-15)
 Z=s.y[:,-1]+(T-T.real)*ode(0,s.y[:,-1])
 x,y,u,v,a,b,c,d=Z
 r=np.sqrt(a*a+b*b);C=np.sqrt((1+a/r)/2);S=b/(2*r*C)
 return np.array([x*C+y*S,r,y*C-x*S,(a*c+b*d)/r,v*C-u*S])
def f(X,L):return final(*X[:2],0,0,L,X[2])[[0,3,4]]
def spectral(X,L):
 a,b,T=X;V=np.array([a,b,0,0,T])
 D=np.array([np.imag(final(*w[:4],L,w[4]))/1e-20 for w in V+1j*1e-20*np.eye(5)]).T
 Q=D[1:,:4]-np.outer(D[1:,4],D[0,:4])/D[0,4]
 S=np.diag([1,1,-1,-1]);A=S@np.linalg.solve(Q,S@Q)
 return np.linalg.eigvals(A[:2,:2]),np.linalg.det(D[[0,3,4]][:,[0,1,4]])
if __name__=='__main__':
 X=[2,0,1.176994396638841]
 for L in np.arange(0,2.01,.05):
    r=root(f,X,args=(L,),tol=1e-12)
    if np.max(abs(r.fun))>1.e-9:break
    X=r.x;X[abs(X)<1.e-12]=0
    print(round(L,3),X,*spectral(X,L),flush=True)
