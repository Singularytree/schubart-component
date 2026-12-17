"""Non-rigorous Fourier diagnostics. Does not read the generated return jet."""
import numpy as np, itertools, time, resource
from scipy.integrate import solve_ivp
from scipy.optimize import root
t0=time.perf_counter()
def ode(t,Y):
 x,y,a,b,w,z,p,q=Y.reshape(8,-1)
 f=x*x-y*y;g=2*x*y;S=x*x+y*y
 m=a-f/2;n=b-g/2;i=a+f/2;j=b+g/2
 M=(m*m+n*n)**(-.5);N=(i*i+j*j)**(-.5)
 dp=m*M**3+i*N**3;dq=n*M**3+j*N**3
 h=m*M**3-i*N**3;k=n*M**3-j*N**3
 A=E-.75*(p*p+q*q)+M+N
 return np.array([w,z,1.5*S*p,1.5*S*q,A*x+.5*S*(x*h+y*k),A*y+.5*S*(x*k-y*h),-S*dp,-S*dq]).ravel()
def integrate(U,T):
 s=solve_ivp(ode,[0,T],U.ravel(),method='DOP853',rtol=4e-14,atol=2e-15)
 if not s.success:raise RuntimeError('integration')
 return s.y[:,-1].reshape(U.shape)
def trial(u):
 global E
 v,t=u;E=3*v*v-2.5
 return integrate(np.array([1.,0,1.5,0,-1.5*v,0,v,0]),t)[[0,6]]
v,T=root(trial,[.41,1.18],tol=1e-12).x
print('Schubart',v,T,trial((v,T)))
def calc(V):
 a,b,c,g,L=V;a=a+2
 A=.75+(b/a)**2;B=b*L/a**2;C=(L/a)**2+.75*g*g+c*c-E-1/a-2/np.sqrt((a/2)**2+b*b)
 f=(-B-np.sqrt(B**2-A*C))/A;e=(L+b*f)/a
 x=np.sqrt((a/2+np.sqrt((a/2)**2+b*b))/2);y=b/(2*x)
 U=c/2+3*f/4;W=e/2+3*g/4
 Y=integrate(np.array([x,y,.75*a,-b/2,x*U+y*W,x*W-y*U,c-f/2,e-g/2]),2*T)
 def axes(Y):
    x,y,a,b,w,z,p,q=Y
    return a+(x*x-y*y)/2,b+x*y,3*(x*x-y*y)/4-a/2,1.5*x*y-b/2
 for it in range(10):
    m,n,r,s=axes(Y)
    h=-(m*r+n*s)/(6*v)
    def inc(P):return ode(0,P.ravel()).reshape(P.shape)*h
    a1=inc(Y);a2=inc(Y+a1/2);a3=inc(Y+a2/2);a4=inc(Y+a3)
    Y=Y+(a1+2*a2+2*a3+a4)/6
 m,n,r,s=axes(Y)
 x,y,a,b,w,z,p,q=Y
 u=(x*w-y*z)/(x*x+y*y);j=(y*w+x*z)/(x*x+y*y)
 D=np.sqrt(m*m+n*n)
 return np.array([D-2,(r*n-s*m)/D,(m*(.75*p+u/2)+n*(.75*q+j/2))/D,(n*(u-p/2)-m*(j-q/2))/D,np.arctan(n/m)])
# Evaluate homogeneous pieces by Cauchy sampling along complex directions
def sample(V,k):
 circle=.0006*np.exp(2j*np.pi*np.arange(12)/12)
 y=calc((V[:,:,None]*circle).reshape(5,-1)).reshape(5,-1,12)
 return (y/circle**k).mean(axis=-1)
D=sample(np.eye(5),1)
A=D[:4,:4]
print('angle',D[4,4]+D[4,:4]@np.linalg.solve(np.eye(4)-A,D[:4,4]))
lam,X=np.linalg.eig(A)
j=[i for i in range(4) if lam[i].imag>0];j.sort(key=lambda i:-lam[i].real)
lam=lam[j];X=X[:,j];X=X/np.array([X[0,0],X[1,1]])
P=np.linalg.inv(np.column_stack((X,X.conj())))[:2]
def W(V,k):return sample(np.vstack([V,np.zeros(V.shape[1])]),k)[:4]
# Quadratic correction on a two-angle grid, then recover the fundamental.
def measure(a,b):
 h=7;z=np.exp(2j*np.pi*np.arange(h)/h)
 phases=np.array(list(itertools.product(z,z))).T
 U=2*(X@(phases*np.array([[a],[b]]))).real
 Q=W(U,2)
 H=0
 for i,j in [(0,0),(2,0),(-2,0),(0,2),(0,-2),(1,1),(-1,1),(1,-1),(-1,-1)]:
    mode=phases[0]**i*phases[1]**j
    H=H+np.linalg.solve((lam[0]**i*lam[1]**j)*np.eye(4)-A,(Q/mode).mean(axis=1))[:,None]*mode
 cubic=W(U,3)+(W(U+.05*H,2)-W(U-.05*H,2))/.1
 return ((P@cubic/phases).mean(axis=1)/lam/[a,b]).imag
x=measure(1,1);y=measure(1,2)
T2=(y-x)/3
T1=x-T2
D=np.column_stack([T1,T2])
print('numerical twist',D,'det',np.linalg.det(D))
if not np.isfinite(D).all() or abs(np.linalg.det(D)+5.363844)>.0001:raise RuntimeError('disagreement')
print('diagnostic only',time.perf_counter()-t0,'seconds',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'KiB')
