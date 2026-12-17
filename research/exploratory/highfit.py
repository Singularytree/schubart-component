from scipy.integrate import solve_ivp
from scipy.optimize import root
import numpy as np
from highfield import field
class V(float):
 def rsqrt(self):return 1/np.sqrt(self)
def shot(Y,q):
 u,v,T=Y
 def ode(t,Y):
    x,y,c,d,a,b,p,z,w=Y
    U=q*q;W=U*q
    m=a-U*x/2;n=b-U*y/2;j=a+U*x/2;k=b+U*y/2
    r=np.sqrt(j*j+k*k);f=(m*m+n*n)**-1.5;g=r**-3
    h=(x*x+y*y)**-1.5
    return r*np.array([2*c,2*d,-x*h+U*U*(m*f-j*g)/2,-y*h+U*U*(n*f-k*g)/2,1.5*W*p,1.5*W*z,-W*(m*f+j*g),-W*(n*f+k*g),1.5*(p*p+z*z)-a*(m*f+j*g)-b*(n*f+k*g)])
 X=solve_ivp(ode,[0,T],[1,0,0,-u,0,1,-v,0,0],method='DOP853',rtol=4e-14,atol=2e-15)
 x,y,c,d,a,b,p,z,w=X.y[:,-1]
 return [x*b-y*a,x*c+y*d,w]
def fit(l,r):
 t=np.cos(np.pi*(np.arange(12)+.5)/12)
 y=[]
 for q in (l+r)/2000+(r-l)*t/2000:
    s=root(shot,[.707,1.155,1.11/(1+1.23*q**3)],args=(q,),tol=1e-12)
    if max(abs(np.array(s.fun)))>1.e-10:raise ArithmeticError('fit')
    y.append(s.x)
 return [[str(int(round(f*10**15))) for f in p] for p in np.polynomial.polynomial.polyfit(t,np.array(y),9).T]
if __name__=='__main__':
 for q in [0,.3,.45,.535,.55,.56]:
    s=root(shot,[.707,1.155,1.11/(1+1.23*q**3)],args=(q,),tol=1e-12)
    print(q,s.x,s.fun)
