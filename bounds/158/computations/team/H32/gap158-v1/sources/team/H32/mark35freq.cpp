#include "hat35diag.hpp"
int main(){
 inputs();
 Fourier d;d.read("hat35freq.dat");
 for(int m=0;m<=4;m++){
    auto f=d.moments(35-m);B sum,err,tail;
    for(int h=0;h<=Modes;h++){
        R v=0,e=0;
        for(auto &row:f.a[h])for(auto &z:row){
           v=max(v,z.up());
           e=max(e,inflate*(z.x.e+z.y.e+1.e-15L*z.up()));
        }
        if(h<192){sum=sum+v;err=err+e;}else tail=tail+v;
    }
    printf("%d %.10Lg %.10Lg %.10Lg\n",m,sum.up(),err.up(),tail.up());
 }
}
