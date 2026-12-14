// H14. Upper certificate for the three virtual erasure integrals for H32/hat35.
#include "gap-vbase.hpp"
constexpr int S=3477, X=3189;
constexpr I Y15=286600000000000LL;
constexpr int Ls[3]={S,S,X}, Ts[3]={X,S,X}; // FI, FO, UI
const B ds=B(Y15)/B(DEN)/B(S);
static_assert(d==500);
using std::max;
struct Ext{
 R a=1e20L,b=-1e20L;
 void include(B z){assert(z.y==0);R m=up(z.e+eps*fabsl(z.x));a=min(a,z.x-m);b=max(b,z.x+m);}
 B ball()const{assert(a<=b);R x=(a+b)*.5L;return B(x,0,up(max(x-a,b-x)));}
};
A4 range(const Hat&H,int t){
 I a=Y15*t,b=Y15*(t+2);
 if(a>=H.x.back()*S||b<=H.x.front()*S)return {};
 Ext v[4];
 if(a<H.x.front()*S||b>H.x.back()*S)for(auto&e:v)e.include(B());
 for(int i=1;i<(int)H.x.size();i++){
  I r=H.x[i-1]*S,s=H.x[i]*S;
  if(r>=b||s<=a)continue;
  for(I u:{max(a,r),min(b,s)}){
   B e=B(u-r)/B(s-r);
   for(int j=0;j<4;j++)v[j].include(H.p[i-1][j]+e*(H.p[i][j]-H.p[i-1][j]));
  }
 }
 A4 p;for(int j=0;j<4;j++)p[j]=v[j].ball();return p;
}
B density(B x){
 B cap=B(14825)/B(100000);
 B a=x-cap;
 if(a.x+a.e<=0)return B(1);
 if(a.x<0)a=B(0,0,a.e);
 B y=a/(x+cap);assert(y.hi()<.33L);
 B t;for(int j=19;j>=0;j--)t=B(2)/B(2*j+1)+t*y*y;
 B u=B(1)-t*y;u.e=up(u.e+1e-17L);return u;
}
A4 weightcell(int t){
 constexpr int M=24;
 A4 q;
 for(int m=0;m<M;m++){
  B x=ds*B(t*2*M+2*m+1,0,1)/B(2*M);
  B y=x*B(DEN)/B(Y15);
  B g=(B(982)/(B(1)+y.scale(164))+B(18)/(B(1)+y/B(10)))*norm0/B(1000)*ex((til0*x).scale(-.5L));
  B a=x.scale(2)/(x+B(1)/B(100))-B(1);
  A4 p={B(1),a,(a*a.scale(3)-B(1)).scale(.5L),a*(a*a.scale(5)-B(3)).scale(.5L)};
  B w=g*density(x)*ds/B(M);
  for(int j=0;j<4;j++)q[j].add(w*p[j]);
 }
 return q;
}
using V4=vector<A4>;
V4 eraseH(const Hat&H,const V4&W){
 V4 out(S),R0(S);for(int i=0;i<S;i++)R0[i]=range(H,i);
 for(int i=0;i<S;i++){
  A4 a;
  for(int j=0;j+i<S;j++){
   const auto&v=R0[i+j];a[0].add((W[j][0]*v[0]).scale(35));
   for(int u=1;u<4;u++){
    // Hat varies over this shell. Pay its full error against the unsigned mass.
    a[0].add(W[j][u].scale(v[u].x)+B(0,0,up(v[u].e*W[j][0].hi())));
    a[u].add((W[j][0]*v[u]).scale(34));
   }
  }
  for(int j=0;j<4;j++)out[i][j]=a[j]/B(35);
 }
 return out;
}
VA gamma2[2];R maxtag[2]={};
void targets(){
 ifstream inp("gap-vprices.dat");
 V4 W(S);for(int i=0;i<S;i++)W[i]=weightcell(i);
 V4 f=eraseH(F,W),u=eraseH(U,W);
 for(auto &v:gamma2)v.resize(S);
 for(int i=0;i<S;i++){
  I p,q;inp>>p>>q;assert(inp&&p>=0&&p<=DEN&&q>=0&&(p>0)==(i<X));
  for(int m=0;m<2;m++){
   if(m&&i>=X)continue;
   B v=m?(B(DEN)/B(p)):(B(q)/B(10000000000000LL));
   B a[4],de,sup;
   for(int j=0;j<4;j++){
    B r=m?(f[i][j]-v*u[i][j]):(u[i][j]-v*f[i][j]);
    de.add(r.e);sup.add(r.hi());a[j]=B(r.x);
   }
   maxtag[m]=max(maxtag[m],sup.hi());
   for(int l=0;l<10;l++){
    B c=(a[lo[l]]*a[hi[l]]).scale(1.5L);if(l==0)c.add((de*de).scale(3));
    gamma2[m][i][l]=c.scale(lo[l]==hi[l]?1:2);
   }
  }
 }
 cout<<"erasure sup "<<maxtag[0]<<" "<<maxtag[1]<<endl;
}
// K <= log(35 t/(t+34))/34 for t=(L-s)/x_min, t>=1.
// step upper: Rational prices rounded up at t = 1.5,2,3,4,5,infinity.
constexpr int rat[]={2,3,4,6,8,10},dm[]={15,13,27,24,24,2};
VA vtop[3];R vmass[3]={};
void fillvt(int f){
 B z=ds*(B(tilt)+B(0,f)*ang),e=ex(z);
 assert(z.hi()<.5L);B v(1);for(int j=32;j>=1;j--)v=B(1)+v*z/B(j+1);
 v.e=up(v.e+1e-37L);v=v*ds;
 vector<B> exps(S);for(int i=0;i<S;i++){exps[i]=v;v=v*e;}
 for(int m=0;m<2;m++){
  VA P(S+1);
  for(int i=0;i<S;i++)for(int l=0;l<10;l++)P[i+1][l]=P[i][l]+exps[i]*gamma2[m][i][l];
  for(int id=m?2:0;id<=(m?2:1);id++){
   vtop[id].resize(n+1);
   for(int j=0;j<=n;j++){
    I w=I(max(j-1,0))*d*S;A10 V;
    for(int u=0;u<6;u++){
     I t=min(I(Ts[id])*573200-2*w,I(Ls[id])*573200-rat[u]*w);
     if(t<=0)continue;
     int stop=int((t+573199)/573200);assert(stop<=Ts[id]);
     for(int l=0;l<10;l++)V[l].add(P[stop][l].scale(dm[u]));
    }
    for(auto&a:V)a=a/B(1000);
    vtop[id][j]=V;
   }
   if(!f){
    B bd;
    for(int i=0;i<Ts[id];i++)for(int l=0;l<10;l++)bd.add(B(exps[i].hi())*B(gamma2[m][i][l].hi()));
    vmass[id]=(bd*B(105)/B(1000)).hi();
   }
  }
 }
}
int lastfilled=-1;
struct Slice{
 int v,lim[2],end[2],last=-1;
 Packet p;B wsum;B cost[3];
 Slice(int a):v(a),p(a){
  for(int m=0;m<2;m++){
   lim[m]=threshold(min(v+1500,42000),m)+1;
   end[m]=v==7000?N-1:threshold(v,m);
  }
  for(auto x:p.M)wsum.add(B(x));
 }
 void skip(B b){for(int id=0;id<3;id++)cost[id].e=up(cost[id].e+(b*wsum*B(vmass[id])).hi());}
 void apply(int f){
  B coeff=B(f?2:1)/per;B h[10][N];
  R r=p.conv(h[0],0,f);
  B rem=powi(B(r),32)*B(p.l1)*B(p.l1)*coeff;
  if(f && rem.hi()<1e-18L){skip(rem);return;}
  if(lastfilled!=f){fillvt(f);lastfilled=f;}
  last=f;fft(h[0]);
  for(int l=1;l<10;l++){p.conv(h[l],l,f);fft(h[l]);}
  for(int j=0;j<N;j++){
   B g=powi(h[0][j],32)/B(34);
   for(int l=9;l>=0;l--)
    h[l][j]=g*(h[0][j]*h[l][j]+(h[lo[l]][j]*h[hi[l]][j]).scale(33));
  }
  B s[3];
  for(int l=0;l<10;l++){
   fft(h[l],true);
   B pref[N+1];
   for(int j=0;j<N;j++)pref[j+1]=pref[j]+h[l][j];
   for(int m=0;m<2;m++){
    if(lim[m]>end[m])continue;
    for(int j=0;j<=n;j++)if(p.M[j]){
     int a=(N+lim[m]-j)%N,b=(N+end[m]-j)%N;
     B t=(b>=a?pref[b+1]-pref[a]:pref[N]-pref[a]+pref[b+1]).scale(p.M[j]);
     if(m){s[0].add(vtop[0][j][l]*t);s[2].add(vtop[2][j][l]*t);}
     else s[1].add(vtop[1][j][l]*t);
    }
   }
  }
  for(int id=0;id<3;id++)cost[id].add(s[id]*coeff);
 }
 void tail(){
  B z=powi(B(p.var)/(ang.scale(NM)),32)*B(p.l1)*B(p.l1)*B(2)/per*B(NM)/B(31);
  skip(z);
 }
};
int main(int argc,char**){
 cout<<setprecision(11);init();read();targets();fillSites();
 vector<Slice> cuts;
 for(int v=7000;v<42000;v+=1500){cuts.emplace_back(v);if(argc>1)break;}
 for(int f=0;f<=NM;f++){

  for(auto& a:cuts)a.apply(f);
  if(f%80==0)cout<<"freq "<<f<<endl;
 }
 B cost[3];for(auto&a:cuts){
  a.tail();cout<<a.v<<" last "<<a.last<<" sum "<<a.wsum.hi();
  for(int j=0;j<3;j++){
   B t=a.cost[j].scale(35);cost[j].add(t);
   cout<<" "<<t.x*1.e6L<<"+-"<<t.e*1.e6L;
  } cout<<endl;
 }
 B sf=cost[0]+cost[1],su=cost[2];
 cout<<"SF SU ppm "<<sf.x*1.e6L<<"+-"<<sf.e*1.e6L<<" "<<su.x*1.e6L<<"+-"<<su.e*1.e6L<<endl;
}
