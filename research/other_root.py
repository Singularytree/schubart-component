"""One real scalar series per collinear coordinate. No compiled kernel."""
from flint import arb as A,ctx
import time,resource
ctx.prec=186
def must(q):
 if not q:raise ArithmeticError('root control')
def delta(x):return A(0,x.upper())
def shoot(a,T):
 x,y,r,p=A(1),-3*a,A(3)/2,a
 E=3*a*a-A(5)/2
 n=47;h=T/140;rho=A(1)/20
 must(h>0 and h<rho)
 tail=delta(4*(h/rho)**n/(1-h/rho))
 def cv(u,v,k):return sum(u[i]*v[k-i] for i in range(k+1))
 for step in range(140):
    # collinear polydisk in time, guard all three denominators
    xx=abs(x)+A('.08');pp=abs(p)+A('.20')
    lo=r-x*x/2-A('.10')-A('.08')*abs(x)-A('.0032')
    hi=r+x*x/2-A('.10')-A('.08')*abs(x)-A('.0032')
    must(lo>0 and hi>0 and abs(x)<2 and abs(r)<3 and abs(p)<1 and abs(y)<A('2.1') and y<A('-.8'))
    f=lo**(-2)+hi**(-2)
    must((abs(y)+A('.75'))*rho/2<A('.08'))
    must(rho*(2*xx*(abs(E)+3*pp*pp/4+1/lo+1/hi)+xx**3*f)<A('.75'))
    must(rho*3*pp*xx**2/2<A('.10') and rho*xx**2*f<A('.20'))
    X=[x];Y=[y];R=[r];P=[p];U=[];A1=[];B1=[];D=[];Q=[];G=[];S=[];C=[];J=[]
    for k in range(n-1):
        U.append(cv(X,X,k))
        A1.append(R[k]-U[k]/2);B1.append(R[k]+U[k]/2)
        for W,Z in [(A1,D),(B1,Q)]:
            Z.append(((k==0)-sum(W[i]*Z[k-i] for i in range(1,k+1)))/W[0])
        G.append((E if k==0 else 0)-3*cv(P,P,k)/4+D[k]+Q[k])
        S.append(cv(D,D,k)+cv(Q,Q,k));C.append(cv(D,D,k)-cv(Q,Q,k));J.append(cv(U,X,k))
        X.append(Y[k]/(2*k+2));Y.append((2*cv(X,G,k)+cv(J,C,k))/(k+1))
        R.append(3*cv(U,P,k)/(2*k+2));P.append(-cv(U,S,k)/(k+1))
    def val(z):
        f=z[-1]
        for j in z[-2::-1]:f=f*h+j
        return f+tail
    x,y,r,p=map(val,[X,Y,R,P])
 return x,y,r,p
if __name__=='__main__':
 t=time.perf_counter()
 a=A('0.4143177272689409453458275824357442361')
 T=A('1.1769943966388413686508090536605544445')
 e=A('1e-29');d=A('1e-26')
 for i in [-1,1]:
    x,y,r,p=shoot(a+delta(e),T+i*d)
    print(i,'time face',x);must(i*x<0)
    x,y,r,p=shoot(a+i*e,T)
    must(abs(x)<d and abs(y)<3 and r>1 and abs(p)<1)
    p+=delta(200*d**3)
    print(i,'velocity face',p);must(i*p>0)
 print('PASS scalar',time.perf_counter()-t,'seconds',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'KiB')
