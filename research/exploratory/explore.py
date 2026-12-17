from scout import *
def F(X,b):return f([X[0],b,X[2]],X[1])
if __name__=='__main__':
 X=[2,0,1.176994396638841]
 for b in np.arange(0,1.81,.025):
    r=root(F,X,args=(b,),tol=1e-12)
    if np.max(abs(r.fun))>1.e-9:break
    X=r.x;X[abs(X)<1.e-12]=0
    print(round(b,3),X,*spectral([X[0],b,X[2]],X[1]),flush=True)
