// Folded Legendre cells for H32 hat35. Computes M=<A,V B> and N=<A,V^2 B> kernels.
// Contains the nonnegative h multiplicity and the nonnegative q multiplicity.
// Pair with symmetric bilinear tests, take the real part without conjugation.
#include "hat35diag.hpp"
#include <memory>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
constexpr int N=1024,J=12,NC=16,HZ=192,Q=222;
struct Z{
 double x=0,y=0;
 Z()=default;
 Z(double a,double b=0):x(a),y(b){}
 Z operator+(const Z&b)const{return {x+b.x,y+b.y};}
 Z operator-(const Z&b)const{return {x-b.x,y-b.y};}
 Z operator*(const Z&b)const{return {x*b.x-y*b.y,y*b.x+x*b.y};}
 Z operator*(double a)const{return {x*a,y*a};}
 Z conj()const{return {x,-y};}
};
struct Tags{
 Z v[NC]{};
 void add(const Tags&z,double a){
    #pragma omp simd
    for(int i=0;i<NC;i++)v[i]=v[i]+z.v[i]*a;
 }
 void add(const Tags&z){
    for(int i=0;i<NC;i++)v[i]=v[i]+z.v[i];
 }
};
inline Tags jet(const Tags&a,const Tags&b){
 Tags z;
 z.v[0]=a.v[0]*b.v[0];
 for(int i:{1,2,3,4,8,12})z.v[i]=a.v[i]*b.v[0]+a.v[0]*b.v[i];
 for(int i=4;i<=12;i+=4)for(int j=1;j<4;j++)
    z.v[i+j]=a.v[i+j]*b.v[0]+a.v[0]*b.v[i+j]+a.v[i]*b.v[j]+a.v[j]*b.v[i];
 return z;
}
struct Poly{
 Tags t[J+1];
 void add(const Poly&b,double a){for(int i=0;i<=J;i++)t[i].add(b.t[i],a);}
 void merge(const Poly&b,const Tags&c,double a){for(int i=0;i<=J;i++)t[i].add(jet(b.t[i],c),a);}
};
struct Weight{int l,sign;double v;};
vector<Weight> tri[J][J];
Z unit[N];
void init(){
 ifstream f("mark35tri.dat");
 for(int n=0;n<J;n++)for(int m=0;m<J;m++)for(int l=0;l<24;l++){
    i64 t;assert(f>>t);
    if(l<J&&t!=0)tri[n][m].push_back({l+1,(l+m+n)&1,double(t/1.e18L)});
 }
 for(int i=0;i<N;i++){
    C a=cis(-pi*min(i,N-i)/N);a=a*a;
    assert(a.x.e+a.y.e<1.e-15L);
    unit[i]={double(a.x.v),double(i<=N/2?a.y.v:-a.y.v)};
 }
}
void prod(Poly&out,const Poly&a,const Poly&b,int h){
 bool sq=&a==&b;
 Poly p[2]{};
 for(int n=0;n<J;n++)for(int m=0;m<=(sq?n:J-1)&&m+n<=14;m++){
    Tags z=jet(a.t[n+1],b.t[m+1]);
    double scale=sq&&m!=n?2:1;
    for(auto g:tri[n][m])p[g.sign].t[g.l].add(z,scale*g.v);
 }
 out.t[0]=jet(a.t[0],b.t[0]);
 Z w=unit[h];
 for(int j=1;j<=J;j++){
    out.t[j]=jet(a.t[0],b.t[j]);out.t[j].add(jet(a.t[j],b.t[0]));
    for(int i=0;i<NC;i++)
       out.t[j].v[i]=out.t[j].v[i]+p[0].t[j].v[i]*(Z(1)+w)+p[1].t[j].v[i]*(Z(1)-w);
 }
}
using Field=array<Poly,N>;
void fft(Field&v,bool inverse=false){
 for(int i=1,j=0;i<N;i++){
    int h=N/2;while(j&h){j^=h;h/=2;}j^=h;if(i<j)swap(v[i],v[j]);
 }
 for(int h=1;h<N;h*=2)for(int j=0;j<h;j++){
    Z a=unit[j*(N/(2*h))];if(inverse)a=a.conj();
    for(int i=j;i<N;i+=2*h){
      auto &p=v[i],&q=v[i+h];
      for(int t=0;t<=J;t++)for(int l=0;l<NC;l++){
         auto x=p.t[t].v[l],y=q.t[t].v[l]*a;
         p.t[t].v[l]=x+y;q.t[t].v[l]=x-y;
      }
    }
 }
 if(inverse)for(auto &p:v)for(auto &t:p.t)for(auto &z:t.v)z=z*(1./N);
}
using Data=Z[5][16][J+1][HZ];
Data* files[296];
void load(const string&dir){
 for(int j=0;j<296;j++){
    string s=dir+"/p"+to_string(j)+".bin";
    int fd=open(s.c_str(),O_RDONLY);assert(fd>=0);
    struct stat st;assert(fstat(fd,&st)==0&&st.st_size==sizeof(Data));
    files[j]=static_cast<Data*>(mmap(nullptr,sizeof(Data),PROT_READ,MAP_PRIVATE,fd,0));
    assert(files[j]!=MAP_FAILED);close(fd);
 }
}
struct Output{
 Z d[2][4][4][Q][J+1]{};
};
void run(int h,const string&path,const array<Fourier,5>&bg){
 auto in=make_unique<Field[]>(5);
 for(int q=0;q<296;q++)for(int k=0;k<5;k++){
    auto &v=in[k];
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)for(int t=0;t<=J;t++){
       Z z=(*files[q])[k][4*i+j][t][h];
       int r=t>0?N-1-q:(N-q)%N;
       int a=4*i+j,b=4*j+i;
       v[q].t[t].v[a]=v[q].t[t].v[a]+z;
       v[r].t[t].v[b]=v[r].t[t].v[b]+z*(t>0&&t%2==0?-1:1);
    }
 }
 for(int k=0;k<5;k++)fft(in[k]);
 Tags A[5];
 for(int s=0;s<=4;s++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){
    auto x=bg[s].a[h][i][j];
    int a=(i==0?1:35-s)*(j==0?1:35-s);
    A[s].v[4*i+j]={double(x.x.v*a),double(x.y.v*a)};
 }
 auto left=make_unique<Field>(),right=make_unique<Field>();
 constexpr double c=.260129103995;
 constexpr double k=35,k2=35*34,k3=k2*33,k4=k3*32;
 for(int i=0;i<N;i++){
    auto &b=in[0][i],&l=in[1][i],&d=in[2][i],&e=in[3][i],&f=in[4][i];
    auto &M=(*left)[i],&NN=(*right)[i];
    Poly L2{},p{},q{};
    prod(L2,l,l,i);
    M.t[0].add(A[0],c);M.merge(b,A[1],k);M.merge(L2,A[2],k2/2);
    NN.add(M,2*c);NN.t[0].add(A[0],-c*c);NN.merge(e,A[1],k);
    prod(p,b,b,i);prod(q,f,l,i);p.add(q,2);prod(q,d,d,i);p.add(q,.5);
    NN.merge(p,A[2],k2);
    b.add(d,1);prod(q,b,L2,i);NN.merge(q,A[3],k3);
    prod(q,L2,L2,i);NN.merge(q,A[4],k4/4);
 }
 fft(*left,true);fft(*right,true);
 auto o=make_unique<Output>();
 R mx[2]{},l1[2]{};
 for(int p=0;p<2;p++){
    auto &v=(p?*right:*left);
    for(int q=0;q<Q;q++)for(int t=0;t<=J;t++)for(int i=0;i<4;i++)for(int j=0;j<4;j++){
       int qr=t>0?N-1-q:(N-q)%N;
       Z z=v[q].t[t].v[4*i+j];
       if(q||t)z=z+v[qr].t[t].v[4*j+i]*(t>0&&t%2==0?-1:1);
       z=z*(1./((i==0?1:35)*(j==0?1:35)));
       o->d[p][i][j][q][t]=z;
       mx[p]=max(mx[p],R(abs(z.x)+abs(z.y)));l1[p]+=abs(z.x)+abs(z.y);
    }
 }
 ofstream f(path+"/mn"+to_string(h)+".bin",ios::binary);
 f.write(reinterpret_cast<const char*>(o.get()),sizeof(Output));f.close();assert(f);
 if(h<4||h%20==0)printf("h %d maxima %.6Lg %.6Lg l1 %.6Lg %.6Lg\n",h,mx[0],mx[1],l1[0],l1[1]);
 fflush(stdout);
}
int main(int argc,char**argv){
 assert(argc==4);inputs();init();load(argv[3]);
 Fourier a;a.read("hat35freq.dat");array<Fourier,5>b;
 for(int k=0;k<5;k++)b[k]=a.moments(35-k);
 int m0=atoi(argv[1]),m1=atoi(argv[2]);assert(m0>=0&&m1<=HZ);
 #pragma omp parallel for schedule(dynamic)
 for(int h=m0;h<m1;h++)run(h,argv[3],b);
}
