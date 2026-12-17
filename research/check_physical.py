"""Diagnostic in physical Jacobi coordinates. No interval code or symmetry formula for the spectrum."""
import json,numpy as np,sys,time
from pathlib import Path
from scipy.integrate import solve_ivp
def orbit(a,b,e,f,T):
 # D, B, C, F
 state=np.array([a,0,0,b,0,e,f,0])
 init=np.r_[state,np.eye(8).ravel()]
 def rhs(t,U):
    D,B,C,F=U[:8].reshape(4,2)
    dD,dB,dC,dF=U[8:].reshape(4,2,8)
    def term(y,J):
        r=np.linalg.norm(y)
        return y/r**3,J/r**3-3*np.outer(y,y@J)/r**5
    k,K=term(D,dD)
    p,P=term(B+D/2,dB+dD/2)
    m,M=term(B-D/2,dB-dD/2)
    return np.concatenate([2*C,1.5*F,(m-p)/2-k,-m-p,np.vstack([2*dC,1.5*dF,(M-P)/2-K,-M-P]).ravel()])
 def crossing(t,Z):return Z[0]*Z[2]+Z[1]*Z[3]
 crossing.direction=1
 crossing.terminal=True
 sol=solve_ivp(rhs,[0,T],init,atol=2e-14,rtol=3e-13,events=crossing,method='DOP853')
 if sol.status!=1:raise ArithmeticError('no half return')
 Z=sol.y[:,-1];x,y=Z[:2]
 R=np.array([[x,y],[-y,x]])/np.hypot(x,y)
 W=np.kron(np.diag([1,-1,1,-1]),R)
 err=np.max(abs(W@Z[:8]-state))
 A=W@Z[8:].reshape(8,8)
 t=np.trace(A)-4
 s=np.trace(A@A)-4
 delta=2*(s+4)-t*t
 roots=np.array([t-np.sqrt(delta),t+np.sqrt(delta)])/4
 if not np.all(np.isfinite(roots)) or err>2e-8:raise ArithmeticError((roots,err))
 return roots,err
def run():
 L,R=json.loads(Path('atlas.json').read_text())
 t=time.perf_counter();count=0
 E=3*.41431772726894095**2-2.5
 for rows in [L,R]:
    for l,r,c,*_ in rows:
        x=(l+r)/2000
        if rows is L:
            if x<.12:continue
            a,j,tmp=np.array(c,dtype=float)[:,0]*1.e-15;b=x
            h=.75+(b/a)**2;k=b*j/a**2
            f=(-k-np.sqrt(k*k-h*((j/a)**2-E-1/a-2/np.hypot(a/2,b))))/h
            e=(j+b*f)/a;expected=_[4]
        else:
            a,b=1,x**(-2)
            e,f,tmp=-np.array(c,dtype=float)[:,0]*1.e-15;f*=x;expected='stable'
        z,err=orbit(a,b,e,f,8)
        print('b' if rows is L else 'q',x,z,err,flush=True)
        if expected!='open' and (max(abs(z))<1)!=(expected=='stable'): raise ArithmeticError('spectrum disagreement')
        count+=1
 print('diagnostic only',count,'centres',time.perf_counter()-t,'seconds')
if __name__=='__main__':run()
