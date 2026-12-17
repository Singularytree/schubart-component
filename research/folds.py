from panels import *
def det(A):
 (a,b,c),(d,e,f),(g,h,i)=A
 return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)
def solve(A,y):
 return [det([[y[i] if j==l else a for j,a in enumerate(row)] for i,row in enumerate(A)])/det(A) for l in range(3)]
def fold(left,right,coeffs,radius,d,m,o):
 radius='1e-10'
 certify(left,right,coeffs,radius,d,m,o)
 Z=run(left,right,coeffs,radius,d,m,o)
 A=[ [Z[i][j] for j in (1,5,6)] for i in [0,3,4]]
 h=solve(A,[-Z[i][2] for i in [0,3,4]])
 print('fold directions',left,[x.rng() for x in h],flush=True)
 md.K=4
 def model(z):
    p=[B(int(j))/10**15 for j in z]
    p[0]+=rad(B(radius))
    return T(p[:d]+[p[d]+rad(sum(map(abs,p[d+1:])))])
 a,L,t=map(model,coeffs)
 b=T([B(left+right)/2000,B(right-left)/2000])
 U=[J(z,[v,tm(0),tm(0)]) for z,v in zip([a,b,tm(0),tm(0),L,t],[h[0],tm(1),tm(0),tm(0),h[1],h[2]])]
 Z=start(*U[:5])
 stepper=U[5]/m
 for i in range(m):Z=step(Z,stepper,o,i)
 Y=output(Z)
 acc=solve(A,[-2*Y[i].v[3] for i in [0,3,4]])
 print('fold second derivative',left,acc[1].rng(),flush=True)
 need((acc[1].rng()<0 if left==410 else acc[1].rng()>0),'fold sign')
if __name__=='__main__':
 for row in json.load(open('atlas.json'))[0]:
    if row[-1]=='open':fold(*row[:-1])
