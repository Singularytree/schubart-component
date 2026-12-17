def field(U):
 x,y,c,d,a,b,p,z=U[:8];q=U[-1]
 u=q*q;t=u*q
 def force(m,n):
    r=(m*m+n*n).rsqrt()
    return m*r*r*r,n*r*r*r,r
 h,i,id0=force(x,y)
 f,g,_=force(a-u*x/2,b-u*y/2)
 j,k,v=force(a+u*x/2,b+u*y/2)
 r=((a+u*x/2)*(a+u*x/2)+(b+u*y/2)*(b+u*y/2))*v
 wx=(f-j)/2;wy=(g-k)/2
 l=x*d-y*c;M=a*z-b*p
 torque=x*wy-y*wx
 Ex=l*d*2-x*id0;Ey=-(l*c*2)-y*id0
 fx=(torque*d+l*wy)*2;fy=-(torque*c+l*wx)*2
 m=(a*a+b*b).rsqrt()
 ang=M*m*m*3/2
 return [r*v for v in [c*2,d*2,-h+u*u*wx,-i+u*u*wy,t*3*p/2,t*3*z/2,-t*(f+j),-t*(g+k),
  (ang*(a*Ex+b*Ey)+q*(b*fx-a*fy))*m,
  (-ang*(b*Ex-a*Ey)+q*(a*fx+b*fy))*m,
  (a*p+b*z)*m*3/2,
  (M*M*m*m*3/2-a*(f+j)-b*(g+k))*m]]
