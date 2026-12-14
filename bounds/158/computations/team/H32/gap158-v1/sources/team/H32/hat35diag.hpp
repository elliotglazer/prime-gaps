#pragma once
#include "hat35ball.hpp"
constexpr int Modes=800;
constexpr int sig=34;
struct Fourier{
 vector<W>a;
 int last=Modes;
 R tail=0;
 void integrate(){
    a.assign(Modes+1,W{});
    B mass;
    for(int j=0;j<1147;j++){
        B lo=B(j)/4000,hi=(j==1146?Y:B(j+1)/4000);
        for(auto [u,w]:gl[16]){
            B x=(lo+hi+(hi-lo)*u)/2;
            B z=shape(x);B v=w*(hi-lo)/2*z*z*den(x);
            mass=mass+v;
            v=v*ex(-sig*x);
            V f=tag(x);G A{};
            for(int i=0;i<4;i++)for(int l=0;l<=i;l++)A[i][l]=v*f[i]*f[l];
            Turn rot(cis(-2*pi*x));
            for(int h=0;h<=Modes;h++){
                C c=rot.get();
                for(int i=0;i<4;i++)for(int l=0;l<=i;l++)a[h][i][l]=a[h][i][l]+c*A[i][l];
                rot.advance();
            }
        }
    }
    // Taylor enclosure on radius .001. Uniform quadrature correction.
    mass.grow(1.e-18L);mass.show("density");
    assert(mass.up()<1.01L);
    for(auto &b:a)for(int i=0;i<4;i++)for(int l=0;l<=i;l++){
       b[i][l].grow(1.e-18L);
       b[l][i]=b[i][l];
    }
 }
 void save(const char *path){
    ofstream f(path);f.precision(23);f<<scientific;
    for(auto &b:a)for(auto &v:b)for(auto &z:v)f<<z.x.v<<" "<<z.x.e<<" "<<z.y.v<<" "<<z.y.e<<"\n";
    assert(f);
 }
 void read(const char *path){
    a.resize(Modes+1);ifstream f(path);
    for(auto &b:a)for(auto &v:b)for(auto &z:v){
        assert(f>>z.x.v>>z.x.e>>z.y.v>>z.y.e);
        z.x.grow(1.e-18L);z.y.grow(1.e-18L);
    }
 }
 Fourier moments(int K)const{
    Fourier g;g.a.resize(Modes+1);
    for(int i=Modes;i>=0;i--){
        auto &u=a[i];auto &p=g.a[i];C z=cpowb(u[0][0],K-2);
        R r=0;
        for(int l=0;l<4;l++)for(int j=0;j<=l;j++){
           C v=z*(u[l][j]*u[0][0]+(u[l][0]*u[0][j])*B(K-1))*(B(i?2:1)/K);
           p[l][j]=p[j][l]=v;
           r=max(r,v.up());
        }
        if(i==g.last&&r<1.e-19L){g.tail=(g.tail+r)*inflate;--g.last;}
    }
    assert(g.last>0);return g;
 }
 G value(B x)const{
    Turn rot(cis(2*pi*x));G o{};
    for(int h=0;h<=last;h++){
        auto u=rot.get();
        for(int i=0;i<4;i++)for(int j=0;j<=i;j++){
           auto &v=a[h][i][j];o[i][j]=o[i][j]+(u.x*v.x-u.y*v.y);
        }
        rot.advance();
    }
    B e=ex(sig*x);
    for(int i=0;i<4;i++)for(int j=0;j<=i;j++){
        auto &v=o[i][j];v.grow(tail);
        v=v*e;
        v.grow(3.e-12L);
        o[j][i]=v;
    }
    return o;
 }
};
