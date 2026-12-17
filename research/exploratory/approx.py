from explore import *
import sys,json
def make(left,right,D,seed):
 x=np.cos(np.pi*(np.arange(12)+.5)/12)
 y=[]
 for b in (left+right)/2+(right-left)*x/2:
    r=root(F,seed,args=(b,),tol=1e-12)
    if max(abs(r.fun))>1.e-10:raise ArithmeticError('fit')
    y.append(r.x)
 return [[str(int(round(f*10**15))) for f in p] for p in np.polynomial.polynomial.polyfit(x,np.array(y),D).T]
if __name__=='__main__':
 a,b,D=map(int,sys.argv[1:4])
 X=[2,0,1.176994396638841]
 for z in np.arange(.01,(a+b)*.0005,.01):X=root(F,X,args=(z,)).x
 print(json.dumps(make(a/1000,b/1000,D,X)))
