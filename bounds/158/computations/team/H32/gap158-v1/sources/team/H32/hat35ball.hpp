#pragma once
#include <cmath>
#include <array>
#include <vector>
#include <cassert>
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <cfenv>
#include <map>
using namespace std;
using i64=int64_t;
using real_t=long double;
using R=real_t;
constexpr R inflate=1.0000000000000002L,eps=1.e-18L,zeroerr=1.e-300L;
static_assert(numeric_limits<R>::digits>=64 && numeric_limits<R>::radix==2);
struct B{
 R v,e;
 B(R x=0,R r=0):v(x),e(r){}
 R up()const{return (abs(v)+e)*inflate+zeroerr;}
 void grow(R t){e=(e+t)*inflate+zeroerr;}
 void show(const char *str) const{printf("%s %.17Lg +/- %.8Lg\n",str,v,e);fflush(stdout);}
};
inline B bnew(R v,R e){return {v,(e+eps*abs(v)+zeroerr)*inflate};}
inline B operator+(const B&a,const B&b){return bnew(a.v+b.v,a.e+b.e);}
inline B operator-(const B&a){return {-a.v,a.e};}
inline B operator-(const B&a,const B&b){return bnew(a.v-b.v,a.e+b.e);}
inline B operator*(const B&a,const B&b){return bnew(a.v*b.v,(abs(a.v)+a.e)*b.e+abs(b.v)*a.e);}
inline B recip(const B&a){
 assert(abs(a.v)>a.e);
 R v=1/a.v;
 return bnew(v,abs(v)*a.e/(abs(a.v)-a.e));
}
inline B operator/(const B&a,const B&b){return a*recip(b);}
B powb(B a,int n){B r=1;for(;n;n>>=1,a=a*a)if(n&1)r=r*a;return r;}
B ex(B a){
 assert(a.up()<=16);a=a/32;
 B t=1;for(int i=25;i>0;i--)t=1+a*t/i;
 t.grow(1.e-32L);
 for(int i=0;i<5;i++)t=t*t;
 return t;
}
B logsmall(B a){
 B u=(a-1)/(a+1);assert(u.up()<.34L);
 B t=0,v=u*u;for(int i=59;i>0;i-=2)t=t*v+B(1)/i;
 t=t*u*2;t.grow(1.e-28L);return t;
}
struct C{
 B x,y;
 C(B a=0,B b=0):x(a),y(b){}
 R up()const{return (x.up()+y.up())*inflate;}
 void grow(R a){x.grow(a);y.grow(a);}
};
C operator*(const C&a,const C&b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
C operator+(const C&a,const C&b){return {a.x+b.x,a.y+b.y};}
C operator*(const C&a,const B&b){return {a.x*b,a.y*b};}
C cpowb(C a,int n){C r(B(1));for(;n;n>>=1,a=a*a)if(n&1)r=r*a;return r;}
C cis(B x){
 // includes input interval. Reduce the argument by 4.
 x=x/4;assert(x.up()<.5L);
 C t(B(1));for(int i=25;i>0;i--)t=C(B(1))+C(-t.y,t.x)*(x/i);
 t.grow(1.e-32L);
 t=t*t;return t*t;
}
struct Turn{
 R re=1,im=0,err=0,u,v,du;
 explicit Turn(C z):u(z.x.v),v(z.y.v),du((z.x.e+z.y.e)*inflate+zeroerr){assert(du<1e-10L);}
 void advance(){
    R x=re*u-im*v,y=im*u+re*v;
    assert(abs(re)<2&&abs(im)<2&&abs(u)<2&&abs(v)<2);
    err=(err+4*du+1.e-17L)*inflate;
    re=x;im=y;
 }
 C get()const{return {B(re,err),B(im,err)};}
};
static const B pi(3.14159265358979323846L,1.e-18L),Y=B(286600)/1000000,cap=B(148250)/1000000;
static B scale,tilt;
using V=array<B,4>;
using G=array<array<B,4>,4>;
using W=array<array<C,4>,4>;
struct Hat{vector<B>x;vector<V>a;};
Hat H[2];
array<B,3477> pinv,qcost;
map<int,vector<pair<B,B>>> gl;
void inputs(){
 assert(fegetround()==FE_TONEAREST);
 ifstream in("hat35.dat");
 i64 d,c,b;assert(in>>d>>c>>b);assert(d==1000000000000000LL);
 scale=B(c)/d;tilt=B(b)/d;
 assert(scale.up()<24 && tilt.up()<13 && tilt.v>tilt.e);
 for(auto &h:H){
    int n;assert(in>>n);h.x.resize(n);h.a.resize(n);
    for(int i=0;i<n;i++){
        i64 z;assert(in>>z);h.x[i]=B(z)/d;
        assert(z>=0&&z<=286600000000000LL);
        if(i)assert((h.x[i]-h.x[i-1]).v>.0005L);
        for(auto &t:h.a[i]){assert(in>>z);t=B(z)/d;assert(t.up()<20);}
    }
 }
 assert(H[1].x.back().up()<.2628L);
 ifstream p("hat35prices.dat");
 for(int i=0;i<3477;i++){
    i64 l,u;assert(p>>l>>u);
    assert((i<3189&&l>0&&u==0)||(i>=3189&&l==0&&u>=0));
    pinv[i]=l?B(1000000000000000LL)/l:B(0);
    qcost[i]=B(u)/10000000000000LL;
    assert(pinv[i].up()<50 && qcost[i].up()<500);
 }
 ifstream g("hat35gauss.dat");int n;
 while(g>>n)for(int j=0;j<n;j++){
    i64 x,w;assert(g>>x>>w);
    gl[n].emplace_back(B(x,1)/1000000000000000000LL,B(w,1)/1000000000000000000LL);
 }
 for(int j:{12,14,16,20,24})assert(int(gl[j].size())==j);
}
V tag(B x){
 B u=(x-B(1)/100)/(x+B(1)/100);
 return {B(1),u,(3*u*u-1)/2,u*(5*u*u-3)/2};
}
B shape(B x){return scale*ex(-tilt*x/2)*(B(982)/(1+164*x/Y)+B(18)/(1+x/(10*Y)))/1000;}
B den(B x){return x.v<cap.v?B(1):1-logsmall(x/cap);}
