// H31. Positive circular folds, 35 sites with k=35 tags. See gap-gatecert31.txt.
#include <cstdlib>
#include <cassert>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <array>
#include <algorithm>
#include <cstdint>
#include <cfloat>
#include <cfenv>
using namespace std;
using R=long double;
using I=int64_t;
static_assert(LDBL_MANT_DIG>=64 && LDBL_MAX_EXP>=16000);
#include "gapgatecert31.inc"
constexpr R eps=1e-18L; // >16 unit roundoffs
inline R up(R x){return (x+1e-900L)*(1+1e-16L);}
struct B{
 R x,y,e;
 B(R r=0,R i=0,R d=0):x(r),y(i),e(d){}
 R u() const{return up(sqrtl(x*x+y*y));}
 R hi() const{return up(u()+e);}
 B conj()const{return B(x,-y,e);}
 B operator+(B z)const{
    return B(x+z.x,y+z.y,up(e+z.e+eps*(fabsl(x)+fabsl(y)+fabsl(z.x)+fabsl(z.y))));
 }
 B operator-(B z)const{return *this+B(-z.x,-z.y,z.e);}
 B operator*(B z)const{
    R a=u(),b=z.u();
    return B(x*z.x-y*z.y,y*z.x+x*z.y,up((e+eps*a)*b+(a+e)*z.e));
 }
 B scale(R r)const{return B(x*r,y*r,up((e+eps*(fabsl(x)+fabsl(y)))*fabsl(r)));}
 B inv()const{
    assert(y==0 && x>2*e);
    return B(1/x,0,up((eps+e/(x-e))/x));
 }
 B operator/(B z)const{return *this*z.inv();}
 void add(B z){*this=*this+z;}
};
B powi(B z,int n){
 B v(1);while(n){if(n&1)v=v*z;n>>=1;if(n)z=z*z;}return v;
}
B ex(B z){
 z=z.scale(.0625L);assert(z.hi()<1);
 B v(1);
 for(int j=33;j>=1;j--)v=B(1)+z*v/B(j);
 v.e=up(v.e+1e-36L);
 for(int j=0;j<4;j++)v=v*v;
 return v;
}
using A4=array<B,4>;using A10=array<B,10>;
B pi(3.1415926535897932384626433832795L,0,eps);
const B per=B(64)/B(100),ang=pi.scale(2)/per;
const I DEN=1000000000000000LL;
constexpr int NM=510;
#ifndef NODE
#define NODE 1000
#endif
constexpr int d=NODE,n=(286600+d-1)/d,N=(n<350?512:1024),c=(148250+d-1)/d;
static_assert((d==1000||d==500) && n+35<N);
constexpr R tilt=18;
int lo[10],hi[10];B tw[N];int rev[N];
void init(){
 assert(fegetround()==FE_TONEAREST);
 for(int a=0,k=0;a<4;a++)for(int b=a;b<4;b++,k++){lo[k]=a;hi[k]=b;}
 for(int j=0;j<N;j++){
  tw[j]=ex(B(0,1)*pi.scale(-2*j)/B(N));
  int x=0,y=j;for(int h=N;h>1;h/=2){x=2*x+(y&1);y>>=1;}rev[j]=x;
 }
}
void fft(B *v,bool inv=false){
 for(int j=0;j<N;j++)if(j<rev[j])swap(v[j],v[rev[j]]);
 for(int L=1;L<N;L*=2)for(int i=0;i<N;i+=2*L)for(int j=0;j<L;j++){
   B w=tw[j*N/(L*2)];if(inv)w=w.conj();
   B a=v[i+j],b=v[i+j+L]*w;
   v[i+j]=a+b;v[i+j+L]=a-b;
 }
 if(inv)for(int j=0;j<N;j++)v[j]=v[j].scale(1.L/N);
}
struct Hat{
 vector<I>x;vector<A4>p;
 void read(istream&in){int m;in>>m;assert(m>0);for(int j=0;j<m;j++){
  I u;in>>u;if(j){assert(u>x.back() && u-x.back()<1200000000000LL);}x.push_back(u);
  A4 q;for(auto&z:q){I y;in>>y;z=B(y)/B(DEN);assert(z.hi()<12);}p.push_back(q);
 }}
 A4 at(I a,I b,B t)const{
   if(a>=x.back()||b<=x[0])return {};
   int j=upper_bound(x.begin(),x.end(),a)-x.begin()-1;
   assert(j>=0&&b<=x[j+1]);
   B h=(B(a-x[j])+t.scale(b-a))/B(x[j+1]-x[j]);
   A4 out;for(int i=0;i<4;i++)out[i]=p[j][i]+h*(p[j+1][i]-p[j][i]);
   return out;
 }
};
Hat F,U;B norm0,til0;
void read(){
 ifstream in("../H32/hat35.dat");I d0,g,b;in>>d0>>g>>b;
 assert(d0==DEN);norm0=B(g)/B(DEN);til0=B(b)/B(DEN);
 assert(norm0.hi()<24&&til0.hi()<13&&til0.x>12);
 F.read(in);U.read(in);assert(in&&F.x.back()==286600000000000LL);
}
using VA=vector<A10>;
VA site(n*(NM+1));
enum {FI,UI,JI,FO,NR};
VA tops[NR];R topmass[NR];
const I xnum=3189LL*286600000000000LL;
static_assert(xnum<INT64_MAX);
// All intervals in the root total use denominator DEN*3477 via integer
// end knots only internally. X' is rational and lies strictly between knots.
// Use a slightly higher split for the inner restriction to avoid rounding it down.
const I Xh=(xnum+3476)/3477;
static_assert(Xh>262231135502821LL);
B phase(B x,int sign){return ex(B(0,sign)*ang*x);}
B node(int m){return B(nodes[m],0,eps);}
B weight(int m){return B(weights[m],0,eps);}
void fillSites(){
 // Quadrature in intervals of length .00025
 for(int i=0;i<n;i++)for(int s=0;s<d;s+=250)for(int m=0;m<24;m++){
  B x=(B(i*d+s+125)+node(m).scale(125))/B(1000000);
  B y=x*B(1000000)/B(286600);
  B t=(B(982)/(B(1)+y.scale(164))+B(18)/(B(1)+y/B(10)))*norm0/B(1000);
  B g2=t*t*ex((B(tilt)+til0)*x.scale(-1));
  B a=x.scale(2)/(B(1)/B(100)+x)-B(1);
  A4 p={B(1),a,(a*a.scale(3)-B(1)).scale(.5L),a*(a*a.scale(5)-B(3)).scale(.5L)};
  B wt=g2*weight(m)/B(8000);
  A10 fac;
  for(int k=0;k<10;k++)fac[k]=p[lo[k]]*p[hi[k]]*wt;
  B w=phase(x,-1),z(1);
  for(int f=0;f<=NM;f++){
   auto& v=site[i+n*f];for(int k=0;k<10;k++)v[k].add(fac[k]*z);z=z*w;
  }
 }
 for(auto &v:site)for(auto &x:v)x.e=up(x.e+1e-22L);
}
void fillTop(){
 vector<I> knots={213300000000000LL,Xh};
 for(auto h:{&F,&U})for(I x:h->x)if(x>knots[0])knots.push_back(x);
 sort(knots.begin(),knots.end());knots.erase(unique(knots.begin(),knots.end()),knots.end());
 for(auto&v:tops)v.resize(NM+1);
 for(int j=1;j<(int)knots.size();j++){
  I a=knots[j-1],b=knots[j];assert(b-a<1200000000000LL);
  bool inner=b<=Xh;
  for(int m=0;m<24;m++){
   B t=(node(m)+B(1)).scale(.5L);
   B x=(B(a)+t.scale(b-a))/B(DEN);
   A4 h=F.at(a,b,t),v=U.at(a,b,t),r;
   for(int k=0;k<4;k++)r[k]=h[k]-v[k];
   B wt=(B(b-a)/B(DEN))*weight(m).scale(.5L)*ex(x.scale(tilt));
   B w=phase(x,1);
   for(int id=inner?FI:FO;id<=(inner?JI:FO);id++){
    A4 &p=(id==UI?v:id==JI?r:h);A10 fac;
    for(int k=0;k<10;k++)fac[k]=(p[lo[k]]*p[hi[k]]*wt).scale(lo[k]==hi[k]?1:2);
    B z(1);
    for(int f=0;f<=NM;f++){
     auto& u=tops[id][f];for(int k=0;k<10;k++)u[k].add(fac[k]*z);z=z*w;
    }
   }
  }
 }
 for(int id=0;id<NR;id++){
  for(auto &v:tops[id])for(auto&x:v)x.e=up(x.e+1e-18L);
  R m=0;for(int k=0;k<10;k++)if(lo[k]==hi[k])m+=4*tops[id][0][k].hi();
  topmass[id]=up(m);
 }
}
struct Packet{
 R M[n+1],D[n],var=0,l1=0;
 int b;
 Packet(int v){
   assert(v%d==0);b=v/d;
   for(int i=0;i<n;i++){
    if(i<b){D[i]=1;continue;}
    B s;for(int t=i-b;t<i;t++)s.add(D[t]);D[i]=min(1.L,(s/B(i)).hi());assert(D[i]<=D[i-1]);
   }
   for(int j=0;j<=n;j++){
    if(!j){M[j]=1;continue;}
    if(j<=b){M[j]=0;continue;}
    B s;for(int t=max(0,j-c);t<=j-b;t++)s.add(M[t]);M[j]=(s/B(j-1)).hi();
   }
   B V,A;
   for(int j=0;j<=n;j++)if(M[j]>0){
    B y=B(d*max(j-1,0))/B(286600);
    B g=(B(982)/(B(1)+y.scale(164))+B(18))*norm0/B(1000);
    V.add((g*g).scale(2*M[j]));
    for(int i=max(0,j-1);i<n;i++)A.add(site[i][0].scale(M[j])*B(D[max(0,i-j)]));
   }
   var=V.hi();l1=A.hi();assert(l1<2&&var<1900);
 }
 // Return ell^1 upper for this finite vector. Matrix radius of each
 // entry also includes error for naive positive real matrix-vector sums.
 R conv(B *a,int k,int f)const{
  const A10* in=site.data()+n*f;B Z;
  for(int j=0;j<=n;j++){
   if(!M[j]){a[j]=B();continue;}
   R x=0,y=0,e=0,ab=0;
   for(int i=max(0,j-1);i<n;i++){
    R d0=D[max(0,i-j)];const B& t=in[i][k];
    x+=t.x*d0;y+=t.y*d0;e+=t.e*d0;ab+=(fabsl(t.x)+fabsl(t.y))*d0;
   }
   a[j]=B(x,y,up(e*(1+1e-15L)+ab*1e-16L)).scale(M[j]);Z.add(a[j].hi());
  }
  return Z.hi();
 }
};
int threshold(int v,bool inner){
 int a=inner?179800:200000,b=inner?239258:262938;
 return max(a,b-3*v/2)/d;
}
B masses[NR];
void one(int v,int v1){
 Packet p(v);
 B val[NR];int late=0;
 B Dirs[2][N];
 for(int h=0;h<2;h++){
  int a=threshold(v1,h)+1,b=v==7000?N-1:threshold(v,h);
  for(int j=a;j<=b;j++)Dirs[h][j]=B(1);
  fft(Dirs[h],true);
 }
 B lab[10][N];
 const B coeff=B(2)/per;
 for(int f=0;f<=NM;f++){
  fill(lab[0],lab[0]+N,B());
  R m=p.conv(lab[0],0,f);
  B skip=powi(B(m),33)*B(p.l1)*B(p.l1)*coeff;
  if(skip.hi()<1e-18L){
   for(int id=0;id<NR;id++)val[id].e=up(val[id].e+skip.hi()*topmass[id]);
   continue;
  }
  late=f;
  fft(lab[0]);
  for(int k=1;k<10;k++){
    fill(lab[k],lab[k]+N,B());p.conv(lab[k],k,f);fft(lab[k]);
  }
  B packets[2][10];
  for(int j=0;j<N;j++){
   B co=powi(lab[0][j],33)/B(35);
   for(int k=0;k<10;k++){
    B a=co*(lab[0][j]*lab[k][j]+(lab[lo[k]][j]*lab[hi[k]][j]).scale(34));
    for(int h=0;h<2;h++)packets[h][k].add(a*Dirs[h][j]);
   }
  }
  for(int id=0;id<NR;id++){
   B u;
   for(int k=0;k<10;k++)u.add(packets[id!=FO][k]*tops[id][f][k]);
   val[id].add((u*coeff).scale(f?1:.5L));
  }
 }
 // Absolute l1 bound on all omitted tag coefficients. Integral test.
 B t=powi(B(p.var)/(ang.scale(NM)),33)*B(p.l1)*B(p.l1)*coeff*B(NM)/B(32);
 cout<<"v "<<v<<" l1 "<<p.l1<<" var "<<p.var<<" freq "<<late<<" errTail "<<t.hi();
 for(int id=0;id<NR;id++){
   val[id].e=up(val[id].e+t.hi()*topmass[id]);
   assert(isfinite(val[id].x)&&isfinite(val[id].e));
   masses[id].add(val[id]);cout<<"  "<<val[id].x*1e6L<<"+-"<<val[id].e*1e6L;
 }
 cout<<endl;
}
int main(int argc,char**argv){
 cout<<setprecision(9);init();read();fillSites();fillTop();
 cout<<"n "<<n<<" c "<<c<<" top ";
 for(auto a:topmass)cout<<a<<" ";
 cout<<endl;
 int step=argc>1?atoi(argv[1]):3000;assert(step>0&&step%d==0);
 for(int v=7000;v<42000;v+=step){
   one(v,min(42000,v+step));if(argc>2)break;
 }
 cout<<"ppm columns FI UI JI FO"<<endl;
 for(auto a:masses)cout<<a.x*1e6L<<"+-"<<a.e*1e6L<<endl;
}
