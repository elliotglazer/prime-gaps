#include "dualhat.hpp"
#include <ctime>
static double block[3][4][4][222][13][2];
int main(int argc,char**argv){
 assert(argc==2&&sizeof(double)==8&&numeric_limits<double>::digits==53);
 inputs();dualhat::init();
 auto t=make_unique<dualhat::Test>();
 FILE*f=fopen(argv[1],"wb");assert(f);
 R mx=0,e=0;
 for(int h=0;h<192;h++){
   t->build(h);
   for(int c=0;c<222;c++)for(int j=0;j<13;j++){
      const auto&A=(*t)[c][j];
      for(int a=0;a<4;a++)for(int b=0;b<4;b++){
         C m=A[a][b],u=A[a+4][b]+A[a][b+4];
         C val[3]={m,m+u*B(-.5L),m+u*B(-1)+A[a+4][b+4]};
         for(int p=0;p<3;p++){
            C r=val[p];auto &w=block[p][a][b][c][j];
            w[0]=r.x.v;w[1]=r.y.v;
            R d=(r.x-B(w[0])).up()+(r.y-B(w[1])).up();
            assert(d<1e-7L&&r.up()<1e6L);
            e=max(e,d);mx=max(mx,r.up());
         }
      }
   }
   assert(fwrite(block,sizeof(block),1,f)==1);
   if(h%32==31||h==0){assert(fflush(f)==0);printf("h %d peak %.9Lg error %.9Lg cpu %.3f\n",h,mx,e,double(clock())/CLOCKS_PER_SEC);fflush(stdout);}
 }
 assert(fclose(f)==0);
}
