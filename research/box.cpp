#include <cmath>
#include <cfenv>
#include <limits>
#include <xmmintrin.h>
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
#include <algorithm>
#include <vector>
#include <stdexcept>
using namespace std;
// Midpoint-radius arithmetic. Compiled IEEE binary64, no contraction or reassociation.
struct I{
 double x=0,r=0;
 I()=default;
 I(double a):x(a){}
 I(double a,double b):x(a),r(b){}
 static I make(double x,double e) {
    return {x,e*1.00000000000001+fabs(x)*3e-16+1e-295};
 }
 I operator-()const{return {-x,r};}
 I operator+(I b)const{return make(x+b.x,r+b.r);}
 I operator-(I b)const{return make(x-b.x,r+b.r);}
 I operator*(I b)const{return make(x*b.x,r*(fabs(b.x)+b.r)+fabs(x)*b.r);}
 double norm()const{return fabs(x)+r;}
 I widen()const{return make(0,norm());}
 I inv()const{
    if(!(fabs(x)>2*r && fabs(x)>.00001 && fabs(x)<1e5))throw 1;
    return make(1/x, r/(fabs(x)*(fabs(x)-r)));
 }
 I rsqrt()const{
    if(!(x>2*r && x>.00001 && x<1e5))throw 2;
    return make(1/sqrt(x), r/((x-r)*sqrt(x-r)));
 }
};
constexpr int D=12;
static thread_local int n,k;
struct T{
 I a[D];
 T()=default;
 T(I x){a[0]=x;}
 T operator+(const T&b)const{T z;for(int j=0;j<=n;j++)z.a[j]=a[j]+b.a[j];return z;}
 T operator-(const T&b)const{T z;for(int j=0;j<=n;j++)z.a[j]=a[j]-b.a[j];return z;}
 T operator*(I b)const{T z;for(int j=0;j<=n;j++)z.a[j]=a[j]*b;return z;}
 void add(const T&b){for(int j=0;j<=n;j++)a[j]=a[j]+b.a[j];}
 void mac(const T&b,const T&c){
    for(int i=0;i<=n;i++){
       for(int j=0;j<=n-i;j++)a[i+j]=a[i+j]+b.a[i]*c.a[j];
       if(i){
          double tail=0;
          for(int j=n-i+1;j<=n;j++)tail+=c.a[j].norm();
          a[n]=a[n]+b.a[i]*I::make(0,tail);
       }
    }
 }
 T operator*(const T&b)const{T z;z.mac(*this,b);return z;}
 I rng()const{I t=a[0];for(int i=1;i<=n;i++)t=t+a[i].widen();return t;}
 T power(bool sq)const{
    // coefficients below n by Euler differentiation, last via exact residual
    T z;
    z.a[0]=sq?a[0].rsqrt():a[0].inv();
    for(int j=1;j<n;j++){
       I s;
       for(int i=1;i<=j;i++)s=s+a[i]*z.a[j-i]*I(sq?(2*j-i):j);
       z.a[j]=-s*a[0].inv()*I(sq?2*j:j).inv();
    }
    T b=sq?(z*z)*(*this):z*(*this);
    I r=rng();
    // 1-u*p^2 = u (ztrue-p)(ztrue+p); 1-u*p=u(ztrue-p)
    I h=-b.a[n]*r.inv();
    if(sq)h=h*(r.rsqrt()+z.rng()).inv();
    // Lower coefficients of the exact residual vanish identically.
    z.a[n]=h;return z;
 }
};
struct J{
 T v[6];
 J operator+(const J &b)const{J z;for(int i=0;i<k;i++)z.v[i]=v[i]+b.v[i];return z;}
 J operator-(const J &b)const{J z;for(int i=0;i<k;i++)z.v[i]=v[i]-b.v[i];return z;}
 J operator*(I b)const{J z;for(int i=0;i<k;i++)z.v[i]=v[i]*b;return z;}
 void mac(const J&b,const J&c){
    v[0].mac(b.v[0],c.v[0]);
    if(k==4)v[3].mac(b.v[1],c.v[1]);
    for(int i=1;i<k;i++){v[i].mac(b.v[i],c.v[0]);v[i].mac(b.v[0],c.v[i]);}
 }
 J operator*(const J &b)const{J z;z.mac(*this,b);return z;}
 J power(bool sq)const{
    J z;z.v[0]=v[0].power(sq);
    T d=z.v[0]*v[0].power(false)*I(sq?-.5:-1.);
    for(int i=1;i<k;i++)z.v[i]=d*v[i];
    if(k==4)z.v[3].add(d*v[0].power(false)*v[1]*v[1]*I(sq?-.75:-1.));
    return z;
 }
};
extern "C" int segment(I* data,int degree,int count,int N,int nc,int dim,const int*ops,const int* rhs){
 try{
   if(std::fegetround()!=FE_TONEAREST || (_mm_getcsr() & 0x8040))throw 6;
   n=degree;k=count;
   if(k<1||k>6||n<1||n>=D||N<2||N>100)throw 9;
   vector<vector<J>> x(nc,vector<J>(N));vector<J> vi(nc);
   auto get=[&](int i,J&b){for(int j=0;j<k;j++)for(int l=0;l<=n;l++)b.v[j].a[l]=data[(i*k+j)*(n+1)+l];};
   for(int i=0;i<=dim;i++)get(i,x[i][0]);
   J h;get(dim+1,h);
   for(int t=0;t<N-1;t++){
     for(int i=dim+1;i<nc;i++){
        auto p=ops+3*(i-dim-1);auto &A=x[p[1]],&B=x[p[2]],&Z=x[i];J &z=Z[t];
        switch(p[0]){
         case 0:z=A[t]+B[t];break;
         case 1:z=A[t]-B[t];break;
         case 2:for(int j=0;j<=t;j++)z.mac(A[j],B[t-j]);break;
         case 3:z=A[t]*I(.5);break;
         case 4:
           if(!t){z=A[0].power(true);vi[i]=A[0].power(false);}
           else{
             J s;
             for(int j=1;j<=t;j++)s.mac(A[j],Z[t-j]*I(j-2*t));
             z=(s*vi[i])*I(2*t).inv();
           }
           break;
         default:throw 3;
        }
     }
     for(int i=0;i<dim;i++)x[i][t+1]=(x[rhs[i]][t]*h)*I(t+1).inv();
   }
   for(int i=0;i<dim;i++)for(int j=0;j<k;j++)for(int l=0;l<=n;l++){
      I t=x[i][N-1].v[j].a[l];
      for(int a=N-2;a>=0;a--)t=t+x[i][a].v[j].a[l];
      if(!(t.norm()<1e10 && t.r>=0))throw 4;
      data[(i*k+j)*(n+1)+l]=t;
   }
   return 0;
 }catch(int e){return e;}
}
