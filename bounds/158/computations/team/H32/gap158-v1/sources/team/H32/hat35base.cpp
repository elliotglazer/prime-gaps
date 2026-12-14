#include "hat35diag.hpp"
constexpr int D=21;
struct Poly{array<B,D+1>a{};Poly(B c=0){a[0]=c;}};
Poly operator*(const Poly&p,const Poly&q){Poly z;for(int j=0;j<=D;j++)for(int l=0;l<=j;l++)z.a[j]=z.a[j]+p.a[l]*q.a[j-l];return z;}
Poly operator+(const Poly&p,const Poly&q){Poly z=p;for(int j=0;j<=D;j++)z.a[j]=z.a[j]+q.a[j];return z;}
Poly operator*(const Poly&p,const B&q){Poly z=p;for(auto &t:z.a)t=t*q;return z;}
Poly pole(B t,B m,B a){Poly z(t/(m+t));B u=-a/(m+t);for(int j=1;j<=D;j++)z.a[j]=z.a[j-1]*u;return z;}
struct Cell{
 B m;
 array<array<B,D+3>,4>d{};
 B A(int i,B u)const{
    B z=d[i][D+2];for(int j=D+1;j>=0;--j)z=z*u+d[i][j];
    z.grow(1.e-21L);return z;
 }
 B L(int i,B u)const{
    B z=0;for(int j=D+2;j>=1;--j)z=z*u+d[i][j]*j;
    z=z*8000;z.grow(1.e-18L);return z;
 }
 void set(int j,V &p,V &q){
    B a=B(1)/8000;m=B(2*j+1)/8000;
    Poly e(ex(-tilt*m/2)),d0=den(m);
    for(int i=1;i<=D;i++){
      e.a[i]=-e.a[i-1]*tilt*a/(i*2);
      if(j>=593)d0.a[i]=(i==1?-a/m:-d0.a[i-1]*a*(i-1)/(i*m));
    }
    Poly u=Poly(B(1))+pole(B(1)/100,m,a)*B(-2);
    Poly u2=u*u;
    Poly ph[4]={Poly(B(1)),u,(u2*B(3)+Poly(B(-1)))*B(.5L),(u2*B(5)+Poly(B(-3)))*u*B(.5L)};
    Poly g=(pole(Y/164,m,a)*B(982)+pole(Y*10,m,a)*B(18))*(scale/1000)*e*d0;
    for(int i=0;i<4;i++){
        Poly y=g*ph[i];
        for(int k=0;k<=D;k++)d[i][k+2]=y.a[k]*a*a/((k+1)*(k+2));
        d[i][1]=a*(p[i]-L(i,-1));
        d[i][0]=q[i]-A(i,-1);
        p[i]=L(i,1);q[i]=A(i,1);
    }
 }
};
vector<Cell> cells;
struct Piece{B t;V a;bool slope;};
vector<Piece> kernels[2];
void make(){
    V p{},q{};cells.resize(1147);
    for(int j=0;j<1147;j++)cells[j].set(j,p,q);
    for(int h=0;h<2;h++){
        auto &x=H[h].x;auto &c=H[h].a;auto &v=kernels[h];
        V slope{};
        for(int i=0;i<(int)x.size();i++){
            Piece z{x[i],{},true};
            for(int j=0;j<4;j++){
                B r=i+1==int(x.size())?B(0):(c[i+1][j]-c[i][j])/(x[i+1]-x[i]);
                assert(r.up()<80000);
                z.a[j]=r-slope[j];slope[j]=r;
            }
            v.push_back(z);
        }
        V f=c.front();for(auto &j:f)j=-j;
        v.push_back({x.front(),f,false});v.push_back({x.back(),c.back(),false});
    }
}
V erase(int h,B y){
    V v{};
    for(auto &P:kernels[h]){
        B x=P.t-y;
        assert(abs(x.v)>x.e&&abs((x-cap).v)>(x-cap).e);
        if(x.v<0)continue;
        int j=int(x.v*4000);assert(0<=j&&j<1147);
        auto &c=cells[j];B u=(x-c.m)*8000;
        assert(u.up()<1.000000001L&&((j<593)==(x.v<cap.v)));
        B a=P.slope?c.A(0,u):c.L(0,u);
        v[0]=v[0]+a*P.a[0]*35;
        for(int l=1;l<4;l++){
            v[l]=v[l]+a*P.a[l]*34;
            v[0]=v[0]+(P.slope?c.A(l,u):c.L(l,u))*P.a[l];
        }
    }
    for(auto &a:v)a=a/35;
    return v;
}
B contract(const G &g,const V &u,const V &v){
    B b;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)b=b+g[i][j]*u[i]*v[j];
    return b;
}
vector<B> steps(){
    vector<B> s;
    for(int j=0;j<=3477;j++)s.push_back(Y*j/3477);
    for(auto &h:H)for(auto x:h.x)for(auto t:{x,x-cap})if(t.v>0&&t.v<Y.v-1.e-13L)s.push_back(t);
    sort(s.begin(),s.end(),[](B a,B b){return a.v<b.v;});
    s.erase(unique(s.begin(),s.end(),[](B a,B b){return abs(a.v-b.v)<1.e-15L;}),s.end());
    assert(s.size()==3807);
    for(unsigned j=1;j<s.size();j++)assert((s[j]-s[j-1]).v>1.e-12L&&(s[j]-s[j-1]).up()<.000083L);
    return s;
}
V hat(B y,int which){
    auto &h=H[which];int j=0;
    while(j<int(h.x.size())&&h.x[j].v<y.v)j++;
    V a{};
    if(j==0||j==int(h.x.size()))return a;
    B t=(y-h.x[j-1])/(h.x[j]-h.x[j-1]);assert(t.v>t.e&&t.up()<1);
    for(int i=0;i<4;i++)a[i]=(1-t)*h.a[j-1][i]+t*h.a[j][i];
    return a;
}
int main(){
 inputs();make();Fourier b;b.read("hat35freq.dat");
 auto r=b.moments(35),e=b.moments(34);auto s=steps();
 printf("cells %zu modes %d %d\n",s.size()-1,r.last,e.last);fflush(stdout);
 for(int j:{10,130,242,284}){
    V E=erase(0,B(j)/1000+B(1)/100000000);E[0].show("erase");E[3].show("erase3");
 }
 B mass,cross,bid1,bid2,qint,pint;
 for(int i=1;i<int(s.size());i++){
    B a=s[i-1],d=s[i]-a;
    int j=int(((a+d/2)*3477/Y).v);assert(0<=j&&j<3477);
    qint=qint+d*qcost[j];pint=pint+d*pinv[j];
    for(auto [t,w]:gl[14]){
        B y=a+d*(1+t)/2;B w1=w*d/2;
        auto k0=y*3477/Y;assert(k0.v>j+k0.e&&k0.v<j+1-k0.e);
        V F=hat(y,0),f=erase(0,y),u=erase(1,y);
        mass=mass+w1*contract(r.value(y),F,F);
        auto A=e.value(y);
        cross=cross+w1*70*contract(A,f,u);
        bid1=bid1+w1*35*contract(A,f,f)*qcost[j];
        bid2=bid2+w1*35*contract(A,u,u)*pinv[j];
    }
 }
 mass.show("F2");cross.show("cross");bid1.show("qF");bid2.show("pU");qint.show("qint");pint.show("pint");
 B pre=cross-bid1-bid2-mass; pre.show("pre");
 assert(pre.v>-0.00808834L && pre.e<1.e-8L);
}
