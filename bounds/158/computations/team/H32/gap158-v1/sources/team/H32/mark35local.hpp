// H32. Signed local kernel as jumps in t=min(x,y), for fixed q=x-y>=0.
#pragma once
#include "hat35ball.hpp"
using Five=array<B,5>;
constexpr int VQ=20;
const B Tupper=B(1173)/4000;
struct Bands{
 int ends[9]={18,33,47,62,77,93,110,135,148};
 int l[9]={1199,5083,7039,6487,5601,4808,3552,2939,1042};
 int h[9]={-22178,-33413,-13695,-7615,-2040,-57,0,0,0};
 B f[9],g[9],a[9];
 Bands(){
   for(int i=0;i<9;i++){
      a[i]=B(ends[i])/1000;
      int t=1000*(ends[i]-(i?ends[i-1]:0));
      g[i]=B(h[i])/t;f[i]=B(l[i])/t+g[i]*34*28939/1000000;
   }
   for(int i=0;i<8;i++){f[i]=f[i]-f[i+1];g[i]=g[i]-g[i+1];}
 }
 Five products(int i,int j) const {
    int m=i==j?1:2;
    return {B(),B(),g[i]*g[j]*m,f[i]*f[j]*m,f[i]*g[j]+(m==2?f[j]*g[i]:B())};
 }
} bands;
struct Jump{B t;Five a{},b{},p{},c{};};
struct CapLog{
 static constexpr int L=59;
 array<array<B,11>,L> a;
 CapLog(){
    for(int j=0;j<L;j++){
        B x=cap+(B(j)+B(.5L))/400;
        a[j][0]=logsmall(x/cap);
        for(int i=1;i<=10;i++)a[j][i]=i==1?recip(x):-a[j][i-1]*(i-1)/(i*x);
    }
 }
 B operator()(B x)const{
    int j=int((x.v-cap.v)*400);assert(j>=0&&j<L);
    B y=x-(cap+(B(j)+B(.5L))/400);assert(y.up()<.00126L);
    B v=a[j][10];for(int i=9;i>=0;i--)v=v*y+a[j][i];v.grow(1.e-23L);return v;
 }
};
struct Slice{
 B q;bool atom;
 vector<Jump> jumps;
 vector<B> knots;
 map<int,Jump> tab;
 void add(int label,B t,Five w,B a=0,B b=0,B p=0,B c=0){
    auto &r=tab[label];r.t=t;
    for(int j=0;j<5;j++){
       r.a[j]=r.a[j]+w[j]*a;r.b[j]=r.b[j]+w[j]*b;
       r.p[j]=r.p[j]+w[j]*p;r.c[j]=r.c[j]+w[j]*c;
    }
 }
 Slice(B delta,int cell,bool point):q(delta),atom(point){
    auto &d=bands;
    for(int i=0;i<9;i++){
       if(!atom&&cell<d.ends[i]){
          Five w{d.f[i],d.g[i]};
          add(0,0,w,1);
          add(d.ends[i],(d.a[i]-q)/2,w,B(-.5L));
       }
       for(int j=0;j<=i;j++){
          int a=d.ends[i]-d.ends[j],s=d.ends[i]+d.ends[j];
          B b=d.a[j],u=(B(s)/1000-q)/2;
          Five w=d.products(i,j);
          if(atom){
             if(cell!=a)continue;
             // one copy per sign, add the transpose even for zero
             add(0,0,w,0,0,B(1)/8);
             add(2*d.ends[j],b,w,0,-b/4,B(-1)/8);
             continue;
          }
          if(cell>=s)continue;
          if(cell<a){
             add(0,0,w,b);
             add(a,(B(a)/1000-q)/2,w,0,B(-3)/8);
             add(s,u,w,-b/8,B(3)/8,0,b*b/16);
          }else{
             add(0,0,w,u,B(-1)/2);
             add(s,u,w,-u/8,B(1)/2,0,u*u/16);
          }
       }
    }
    if(tab.empty())return;
    knots={B(0),Tupper};
    for(auto &[key,r]:tab){
        assert(r.t.v>=0&&r.t.up()<.149L);
        jumps.push_back(r);
        if(key)knots.push_back(r.t);
        if((r.t+cap).v<Tupper.v-1.e-16L)knots.push_back(r.t+cap);
    }
    // quadrature split only
    for(int t:{2,5,11})knots.push_back(B(t)/1000);
    sort(knots.begin(),knots.end(),[](B a,B b){return a.v<b.v;});
    knots.erase(unique(knots.begin(),knots.end(),[](B a,B b){return abs(a.v-b.v)<1.e-15L;}),knots.end());
 }
 Five density_at(B t)const{
    static const CapLog lg;
    Five out{};
    for(auto &r:jumps){
       B x=t-r.t;
       assert(abs(x.v)>x.e);
       if(x.v<0)break;
       assert(abs((x-cap).v)>(x-cap).e);
       B a=1,b=x,p=x*x,c=0;
       if(x.v>cap.v){
          a=1-lg(x);
          b=x*a+(x-cap);
          if(atom)p=x*x*a+2*x*(x-cap)-(x*x-cap*cap)/2;
          if(!atom)c=recip(x);
       }
       for(int j=atom?2:0;j<5;j++)out[j]=out[j]+r.a[j]*a+r.b[j]*b+(atom?r.p[j]*p:r.c[j]*c);
    }
    return out;
 }
 template<typename Op> void run(int order,Op op)const{
    if(jumps.empty())return;
    for(unsigned j=1;j<knots.size();j++){
       B a=knots[j-1],b=knots[j];int m=max(1,int(ceil((b-a).v/.005L)));
       B len=(b-a)/m;assert(len.up()<.00501L);
       for(int u=0;u<m;u++){
          B t0=a+u*len;
          for(auto [v,w]:gl.at(order)){
             B t=t0+(1+v)*len/2;
             op(t,density_at(t),w*len/2);
          }
       }
    }
    if(!atom)for(auto &r:jumps)if(r.t.v>0)op(r.t,r.c,B(-1));
 }
};
