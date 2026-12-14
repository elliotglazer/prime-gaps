#include "hat35diag.hpp"
int main(){
 inputs();
 Fourier d;d.integrate();d.save("hat35freq.dat");
 for(int i:{31,34,35}){
    auto K=d.moments(i);printf("K %d M %d rem %Lg\n",i,K.last,K.tail);
    for(int j:{75,150,240,285})K.value(B(j)/1000)[0][0].show("measure");
 }
}
