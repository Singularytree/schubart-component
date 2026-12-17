import mpmath as mp
mp.mp.dps=54
def shoot(a,T):
 E=3*a**2-mp.mpf('2.5')
 x,y,r,p=1,-3*a,mp.mpf('1.5'),a
 n=48;h=T/24
 def cv(u,v,k):return sum(u[i]*v[k-i] for i in range(k+1))
 for step in range(24):
    X=[mp.mpf(x)];Y=[y];R=[r];P=[p];U=[];V=[];A=[];B=[];D=[];Q=[];G=[];S=[];C=[];J=[]
    for k in range(n):
        U.append(cv(X,X,k))
        A.append(R[k]-U[k]/2);B.append(R[k]+U[k]/2)
        for W,Z in [(A,D),(B,Q)]:
            Z.append(((k==0)-sum(W[i]*Z[k-i] for i in range(1,k+1)))/W[0])
        G.append((E if k==0 else 0)-3*cv(P,P,k)/4+D[k]+Q[k])
        S.append(cv(D,D,k)+cv(Q,Q,k));C.append(cv(D,D,k)-cv(Q,Q,k));J.append(cv(U,X,k))
        X.append(Y[k]/(2*k+2));Y.append((2*cv(X,G,k)+cv(J,C,k))/(k+1))
        R.append(3*cv(U,P,k)/(2*k+2));P.append(-cv(U,S,k)/(k+1))
    x,y,r,p=[mp.polyval(z[::-1],h) for z in [X,Y,R,P]]
 return x,p
print(mp.findroot(shoot,(mp.mpf('.4143'),mp.mpf('1.177')),solver='mdnewton',tol=mp.mpf('1e-43')))
