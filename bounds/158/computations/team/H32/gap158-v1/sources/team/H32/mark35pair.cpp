#include "hat35ball.hpp"
struct Z2 {double x,y;};
constexpr int slots=4*4*222*13;
int main(int argc,char**argv){
 assert(argc==3);
 Z2 d[3][slots],s[2][slots];
 ifstream f(argv[2],ios::binary);B out[2][3]{};
 for(int h=0;h<192;h++){
    f.read((char*)d,sizeof(d));assert(f);
    ifstream m(string(argv[1])+"/mn"+to_string(h)+".bin",ios::binary);
    m.read((char*)s,sizeof(s));assert(m&&m.peek()==EOF);
    for(int i=0;i<2;i++)for(int j=0;j<3;j++){
        B z;
        for(int l=0;l<slots;l++){
           Z2 a=d[j][l],b=s[i][l];
           z=z+B(b.x)*B(a.x,1.001e-7L)-B(b.y)*B(a.y,1.001e-7L);
        }
        out[i][j]=out[i][j]+z;
    }
 }
 assert(f.peek()==EOF);
 for(auto &v:out)for(auto &z:v)z.show("paired");
 B corr=out[0][1]*2-out[1][2]-out[1][0];
 B c=corr-out[1][2]/13-out[1][0]/25;
 corr.show("corr");c.show("C");
 assert(c.v>.0097399L&&c.e<1.e-7L);
}
