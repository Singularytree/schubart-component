// Minimal C ABI for FLINT 3.6.0 on LP64, arbitrary precision real balls.
#include <cstdint>
#include <vector>
#include <string>
#include <stdexcept>
#include <sstream>
#include <cstring>
struct Raw{long exp,size; union{unsigned long words[2];struct{long alloc;unsigned long* d;} ptr;} data;long re;unsigned long rm;};
static_assert(sizeof(Raw)==48 && sizeof(long)==8);
extern "C" {
void arb_init(Raw*); void arb_clear(Raw*);void arb_set(Raw*,const Raw*);
void arb_one(Raw*);void arb_neg(Raw*,const Raw*);
void arb_dot(Raw*,const Raw*,int,const Raw*,long,const Raw*,long,long,long);
void arb_set_si(Raw*,long);void arb_rsqrt(Raw*,const Raw*,long);
void arb_add(Raw*,const Raw*,const Raw*,long);void arb_sub(Raw*,const Raw*,const Raw*,long);
void arb_mul(Raw*,const Raw*,const Raw*,long);void arb_div(Raw*,const Raw*,const Raw*,long);
void arb_mul_si(Raw*,const Raw*,long,long);void arb_div_ui(Raw*,const Raw*,unsigned long,long);
void arb_add_error(Raw*,const Raw*);void arb_mul_2exp_si(Raw*,const Raw*,long);
int arb_set_str(Raw*,const char*,long);char* arb_get_str(const Raw*,long,unsigned long);
void flint_free(void*);
}
static thread_local long P=220;
struct R:Raw{
 R(){arb_init(this);}
 R(long k){arb_init(this);arb_set_si(this,k);}
 R(const R&b){arb_init(this);arb_set(this,&b);}
 ~R(){arb_clear(this);}
 R& operator=(const R&b){if(this!=&b)arb_set(this,&b);return *this;}
 R operator-()const{R t;arb_neg(&t,this);return t;}
 R operator+(const R&b)const{R t;arb_add(&t,this,&b,P);return t;}
 R operator-(const R&b)const{R t;arb_sub(&t,this,&b,P);return t;}
 R operator*(const R&b)const{R t;arb_mul(&t,this,&b,P);return t;}
 R operator/(const R&b)const{R t;arb_div(&t,this,&b,P);return t;}
 R operator*(long a)const{R t;arb_mul_si(&t,this,a,P);return t;}
 R operator/(unsigned long a)const{R t;arb_div_ui(&t,this,a,P);return t;}
 R rsqrt()const{R t;arb_rsqrt(&t,this,P);return t;}
};
static_assert(sizeof(R)==48);
using V=std::vector<R>;
R cv(const V&x,const V&y,int k,int from=0){R a;if(k>=from)arb_dot(&a,nullptr,0,&x[from],1,&y[k-from],-1,k-from+1,P);return a;}
void plus(R&x,const R&a){arb_add(&x,&x,&a,P);}
void inc(R&x,const V&a,const V&b,int k,int sign=0){arb_dot(&x,&x,sign,a.data(),1,&b[k],-1,k+1,P);}
struct Op{int code,a,b;};
extern "C" const char* advance(const char* input,int N,int n,int count,int nt,const int* parts,const int* instructions,const int* rhs){
 static thread_local std::string answer;
 std::istringstream src(input);std::ostringstream out;
 auto read=[&](){std::string t;R r;if(!std::getline(src,t)||arb_set_str(&r,t.c_str(),P)!=0) throw std::runtime_error("bad enclosure");return r;};
 R h=read();
 std::vector<std::vector<std::pair<int,int>>> pairs(n);
 for(int j=0;j<nt;j++){auto p=parts+3*j;pairs.at(p[0]).push_back({p[1],p[2]});}
 std::vector<std::vector<V>> data(count,std::vector<V>(n,V(N)));
 std::vector<int> deg(n);
 for(int i=0;i<9;i++)for(int j=0;j<n;j++)data[i][j][0]=read();
 for(int j=0;j<n;j++)deg[j]=parts[3*nt+j];
 for(int k=0;k<N-1;k++){
   for(int i=9;i<count;i++){
     auto p=instructions+3*(i-9); auto &a=data.at(p[1]);auto &b=data.at(p[2]);auto &z=data[i];
     for(int j=0;j<n;j++){
       R &t=z[j][k];
       if(p[0]==0)t=a[j][k]+b[j][k];
       if(p[0]==1)t=a[j][k]-b[j][k];
       if(p[0]==2)for(auto [l,r]:pairs[j])inc(t,a[l],b[r],k);
       if(p[0]==3)t=a[j][k]/2;
       // u Dz = -z Du / 2. At positive amplitude degree use amplitude Euler,
       // otherwise use time Euler. z_{j,k} is the only unknown in this equation.
       if(p[0]==4){
         if(!j){
            if(!k)t=a[0][0].rsqrt();
            else{
              for(int m=1;m<=k;m++)t=t-a[0][m]*z[0][k-m]*(2*k-m);
              t=t/(a[0][0]*(2*k));
            }
         }else{
            for(auto [l,r]:pairs[j]){
              if(!l){if(k)t=t-cv(a[0],z[j],k,1)*(2*deg[j]);}
              else t=t-cv(a[l],z[r],k)*(2*deg[j]-deg[l]);
            }
            t=t/(a[0][0]*(2*deg[j]));
         }
       }
     }
   }
   for(int i=0;i<8;i++)for(int j=0;j<n;j++)data[i][j][k+1]=data.at(rhs[i])[j][k]/(k+1);
 }
 for(int i=0;i<8;i++)for(int j=0;j<n;j++){
    auto &v=data[i][j];R a=v.back();
    for(int k=N-2;k>=0;k--)a=a*h+v[k];
    char* s=arb_get_str(&a,64,1);out<<s<<'\n';flint_free(s);
 }
 answer=out.str();return answer.c_str();
}
