#include "mark35local.hpp"
#include <omp.h>
#include <string>
#include <complex>
#include <memory>
// Create checked scalar kernels for angular signed moments. Frequency list 0..M-1.
constexpr int M=192,J=5,RK=16,NC=J*RK,Keep=12,Rows=Keep+1;
using Dbl=double;
struct PhaseRow{alignas(64) Dbl v[2*M];};
struct Bound{
 R tv=0,full=0,err=0;
 void add(const Bound&b){tv=(tv+b.tv)*inflate;full=(full+b.full)*inflate;err=(err+b.err)*inflate;}
};
struct Kernel{
 alignas(64) Dbl a[NC][2*M]{};
 Bound b[J]{};
 R eang[J]{};
 int pts=0;
 void add(B t,B q,Five vals,B weight){
    B c=t+q/2;
    B g=shape(t)*shape(t+q)*weight;
    B v=g*ex(-34*c);
    V x=tag(t+q),y=tag(t);
    G xy{};
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)xy[i][j]=x[i]*y[j];
    C z=cis(-pi*c);Turn rot(z*z);
    PhaseRow p;
    for(int h=0;h<M;h++){p.v[2*h]=double(rot.re);p.v[2*h+1]=double(rot.im);rot.advance();}
    assert(rot.err<1.e-12L);
    for(int j=0;j<J;j++){
       if(vals[j].v==0&&vals[j].e<1.e-200L)continue;
       B u=v*vals[j];R r=0;
       b[j].tv=(b[j].tv+u.up())*inflate;
       b[j].full=(b[j].full+(g*vals[j]).up())*inflate;
       for(int i=0;i<4;i++)for(int l=0;l<4;l++){
          B w=u*xy[i][l];
          r=max(r,w.e);
          Dbl y0=double(w.v);
          Dbl *out=a[j*16+4*i+l];
          #pragma omp simd
          for(int h=0;h<2*M;h++)out[h]+=p.v[h]*y0;
       }
       eang[j]=(eang[j]+r)*inflate;
    }
    pts++;
 }
 void complete(){
    assert(pts<5000);
    for(int j=0;j<J;j++)
       b[j].err=(b[j].tv*5.e-12L+2*eang[j]+1.e-180L)*inflate;
 }
};
array<array<B,VQ>,VQ> pols;
struct Trans{
 alignas(64) Dbl a[NC][Rows][2*M]{};
 alignas(64) Dbl tail[NC][VQ-Keep][2*M]{};
 Bound b[2][J]{};
 R lost[J]{},norm[J][VQ]{};
 void consume(Kernel &p,int node,B w,bool atom){
    const auto &pol=pols[node];
    for(int i=0;i<(atom?1:VQ);i++){
        B wk=atom?B(1):w*(2*i+1)*pol[i]/2000;
        if(!atom)assert(wk.e<1.e-11L*w.v*(2*i+1)/2000);
        Dbl coeff=double(wk.v);
        for(int j=0;j<NC;j++){
           auto dst=atom?a[j][0]:(i<Keep?a[j][i+1]:tail[j][i-Keep]);
           #pragma omp simd
           for(int h=0;h<2*M;h++)dst[h]+=coeff*p.a[j][h];
        }
    }
    for(int j=0;j<J;j++){
        auto &r=p.b[j];R fac=atom?1:w.up()/2000;
        Bound s{r.tv*fac*inflate,r.full*fac*inflate,(r.err+2.e-11L*r.tv)*fac*inflate};
        b[atom][j].add(s);
    }
 }
 void finish(){
    for(int j=0;j<J;j++)for(int u=0;u<VQ;u++){
       R mx=0;
       for(int l=j*16;l<(j+1)*16;l++){
          auto s=u<Keep?a[l][u+1]:tail[l][u-Keep];
          for(int h=0;h<M;h++)mx=max(mx,R(abs(s[2*h])+abs(s[2*h+1])));
       }
       norm[j][u]=mx*inflate;
       if(u>=Keep)lost[j]+=norm[j][u];
    }
 }
};
void cell(int n,string path){
 auto k=make_unique<Trans>();
 int cost=0,node=0;
 for(auto [x,w]:gl.at(VQ)){
    B q=(B(n)+(x+1)/2)/1000;
    Slice s(q,n,false);
    auto buf=make_unique<Kernel>();
    s.run(20,[&](B t,Five f,B ww){buf->add(t,q,f,ww);});
    buf->complete();cost+=buf->pts;
    k->consume(*buf,node++,w,false);
 }
 Slice s(B(n)/1000,n,true);
 if(!s.jumps.empty()){
    auto buf=make_unique<Kernel>();
    s.run(20,[&](B t,Five f,B ww){buf->add(t,s.q,f,ww);});
    buf->complete();cost+=buf->pts;
    k->consume(*buf,0,B(1),true);
 }
 k->finish();
 string fname=path+"/p"+to_string(n);
 // One contiguous file per cell. Keep for replay through the last contraction.
 ofstream f(fname+".bin",ios::binary);
 f.write(reinterpret_cast<const char*>(k->a),sizeof(k->a));f.close();assert(f);
 ofstream g(fname+".bnd");g.precision(20);g<<scientific;
 for(int j=0;j<J;j++){
    for(int i=0;i<2;i++){
       Bound &u=k->b[i][j];g<<u.tv<<" "<<u.full<<" "<<u.err<<" ";
    }
    for(int i=0;i<VQ;i++)g<<k->norm[j][i]<<" ";
    g<<"\n";
 }
 g.close();assert(g);
 if(n<3||n%10==0)printf("cell %d pts %d mass %.6Lg err %.4Lg tail %.3Lg double %.5Lg\n",n,cost,k->b[0][0].tv,k->b[0][0].err,k->lost[0],k->b[0][2].tv);
 fflush(stdout);
}
int main(int argc,char**argv){
 assert(argc==4);inputs();
 ifstream in("mark35leg.dat");
 for(auto &v:pols)for(int j=0;j<VQ;j++){i64 x;assert(in>>x);v[j]=B(x,j*j+1)/1000000000000000000LL;}
 int n0=atoi(argv[1]),n1=atoi(argv[2]);
 printf("step .001 M %d GL %d L %d size %zu\n",M,VQ,Keep,sizeof(Trans::a));fflush(stdout);
 #pragma omp parallel for schedule(dynamic)
 for(int n=n0;n<n1;n++)cell(n,argv[3]);
}
