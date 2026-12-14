#pragma once
#include <memory>
#include "../H32/hat35ball.hpp"
// H5 1416. Call inputs() then dualhat::init() before Test::build(h).
namespace dualhat {
constexpr int ANG=8,Cells=222,Deg=12,Tr=18,Ord=Tr+3;
constexpr R Move=7e-9L;
using Mat=array<array<C,ANG>,ANG>;
using Output=array<array<Mat,Deg+1>,Cells>;
static B g0,g;
static R val[400][2][ANG];
struct Piece{
 int k;
 B wt[2][Deg+1][Ord+1]{};
};
static vector<Piece> parts[Cells];
static B coeff[2][2][Ord+1][Tr+1];
inline void init(){
 g0=H[0].x.front();g=(Y-g0)/400;
 assert(g.up()<.000554L&&g.v>.000553L&&g.v-g.e>.000553L);
 for(int t:{0,1}){
   auto &h=H[t];int n=int(h.x.size())-1;
   assert(n==(t?179:201));int last=2*n-2;
   for(int a=0;a<4;a++){
      B tv=h.a[0][a].up()+h.a[n][a].up();
      for(int i=0;i<=n;i++){
         int j=i==0?0:(i==n?last:2*i-1);
         assert((h.x[i]-g0-j*g).up()<5.3e-16L);
         assert(h.a[i][a].up()<12);
         if(i)tv=tv+(h.a[i][a]-h.a[i-1][a]).up();
      }
      assert(tv.up()<28);
      for(int i=0;i<last;i++)for(int v:{0,1}){
         int j=i+v;
         B z;
         if(!j)z=h.a[0][a];
         else if(j==last)z=h.a[n][a];
         else if(j%2)z=h.a[(j+1)/2][a];
         else z=(h.a[j/2][a]+h.a[j/2+1][a])/2;
         assert(z.e<1e-16L);
         val[i][v][4*t+a]=z.v;
      }
   }
 }
 // B_u(1-l+l w), B_v(l w) are affine in l.
 for(auto [x,W]:gl.at(16)){
    B w=(x+1)/2;
    B u0[2][2]={{0,1-w},{1,w-1}},v0[2][2]={{1,-w},{0,w}};
    B p=W/2;
    for(int m=0;m<=Tr;m++){
       for(int u:{0,1})for(int v:{0,1})for(int a:{0,1})for(int b:{0,1}){
          B&r=coeff[u][v][1+m+a+b][m];
          r=r+p*u0[u][a]*v0[v][b];
       }
       p=p*(x/2)/(m+1);
    }
 }
 // exact common denominator for q and g breakpoints
 constexpr i64 num=286600000000000LL-65064868207467LL,den=400000000000000000LL;
 assert((g-B(num)/den).up()<1e-18L);
 for(int c=0;c<Cells;c++){
    i64 left=i64(c)*(den/1000),right=left+den/1000;
    for(i64 k=left/num;k<400&&num*k<right;k++){
       i64 a=max(left,num*k),b=min(right,num*(k+1));assert(a<b);
       parts[c].emplace_back();auto &p=parts[c].back();p.k=k;
       auto add=[&](B s,B u,B wt,bool at){
           B P[Deg+1]{};P[0]=at?1:0;
           if(!at){
              B x=2*u-1;P[1]=1;
              if(Deg>=2)P[2]=x;
              for(int j=2;j<Deg;j++)P[j+1]=((2*j-1)*x*P[j]-(j-1)*P[j-1])/j;
           }
           for(int d:{0,1}){
               B z=wt;
               for(int m=1;m<=Ord;m++){
                  z=z*(d?s:1-s);
                  for(int j=at?0:1;j<=(at?0:Deg);j++){
                     B&r=p.wt[d][j][m];r=r+z*P[j];
                  }
               }
           }
       };
       if(a==left)add(B(a-num*k)/num,0,1,true);
       for(auto [x,w]:gl.at(20)){
          B z=(x+1)*(b-a)/2;
          add((z+(a-num*k))/num,(z+(a-left))/(den/1000),w*(b-a)/(2*(den/1000)),false);
       }
    }
 }
}
struct Sum {R re=0,im=0;};
struct Work {
 Sum arr[401][2][2][8][8]{};
 R err[401]{};
 void make(int h){
   B omega=pi*(2*h);
   C phase[801];
   for(int i=1;i<=799;i++){
      B s=g0+g*i/2;
      B a=h*s;
      B y=(a-roundl(a.v))*pi;
      C z=cis(y);phase[i]=z*z*(ex(34*s)*g);
   }
   for(int k=0;k<400;k++){
      R r=0,mag=0;
      for(int i=0;i<400-k;i++){
         auto p=phase[2*i+k+1];
         r+=p.x.e+p.y.e;mag+=p.up();
         for(int u:{0,1})for(int a=0;a<8;a++){
            R x=val[i+k][u][a]*p.x.v,y=val[i+k][u][a]*p.y.v;
            for(int v:{0,1})for(int b=0;b<8;b++){
               R w=val[i][v][b];auto &s=arr[k][u][v][a][b];
               s.re+=x*w;s.im+=y*w;
            }
         }
      }
      err[k]=150*r+1.e-14L*mag+1.e-25L;
   }
 }
};
struct Test:Output{
 void build(int h){
   assert(h>=0&&h<=192);
   auto w=make_unique<Work>();w->make(h);
   C lam(g*34,g*pi*(2*h)),f(B(1)),U[2][2][Ord+1]{};
   assert(lam.up()<.69L);
   for(int m=0;m<=Tr;m++){
      for(int a:{0,1})for(int b:{0,1})for(int k=1+m;k<=3+m;k++)
         U[a][b][k]=U[a][b][k]+f*coeff[a][b][k][m];
      f=f*lam;
   }
   for(int c=0;c<Cells;c++)for(int j=0;j<=Deg;j++){
      Mat &out=(*this)[c][j];
      for(auto &row:out)for(auto&v:row)v=C();
      for(auto &p:parts[c])for(int d:{0,1})for(int u:{0,1})for(int v:{0,1}){
         C co;
         for(int m=1;m<=Ord;m++)co=co+U[d?v:u][d?u:v][m]*p.wt[d][j][m];
         int k=p.k+d;
         for(int a=0;a<8;a++)for(int b=0;b<8;b++){
            Sum z=w->arr[k][u][v][a][b];
            out[a][b]=out[a][b]+C(B(z.re,w->err[k]),B(z.im,w->err[k]))*co;
         }
      }
      for(auto &row:out)for(auto &v:row)v.grow(Move);
   }
 }
};
}
