#define main unused_fault_driver
#include "faults.cpp"
#undef main
int main(int argc,char**argv){if(argc!=2)return 1;init();ofstream out(argv[1]);
 for(int b:{1,2,5})for(int a=0;a<6;a++)for(int c=0;c<6;c++)if(a!=c)for(int h=0;h<16;h++){
  for(int d=0;d<6;d++)for(int f=d;f<6;f++){
   int C[6]={a,c,d,f,0,b},g=0,wild=0;
   for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(i<4){int t=rel(C[i],C[j]);if(j>=4&&i<2)t=h>>(2*i+j-4)&1;
    if(t==-1)wild|=bit(i,j);else if(t)g|=bit(i,j);
   }
   int best=0,sgn=rel(0,b)?1:-1;for(int z=wild;;z=(z-1)&wild){int v=g|z,v2=v^1;
    auto gain=[&](int w){return sgn*(hit[w|bit(4,5)]-hit[w]);};best=max(best,gain(v)-gain(v2));if(!z)break;
   }if(best)out<<b<<' '<<a<<' '<<c<<' '<<h<<' '<<d<<' '<<f<<' '<<best<<'\n';
  }
 }}
