#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
int bit(int i,int j){if(i>j)swap(i,j);return 1<<(j*(j-1)/2+i);}
int rel(int i,int j){return i==j?-1:(i<5&&j<5&&((i-j+5)%5==1||(j-i+5)%5==1));}
int hit[32768],charge[1024];
void init(){array<int,6> p{0,1,2,3,4,5};do{int g=0;for(int i=0;i<5;i++)g|=bit(p[i],p[(i+1)%5]);hit[g]=1;}while(next_permutation(p.begin(),p.end()));
 for(int s=1;s<1024;s++){
  bool yes=true;for(int i=1;i<5;i++)for(int j=0;j<i;j++)if(s&bit(i,j))for(int a=1;a<5;a++)for(int b=0;b<a;b++)if(i!=a&&i!=b&&j!=a&&j!=b&&(s&bit(a,b)))yes=false;
  if(yes)charge[s]=12/__builtin_popcount(unsigned(s));
 }}
void write_charge(ofstream& o){for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)for(int c=0;c<6;c++)for(int d=c;d<6;d++)for(int f=d;f<6;f++){
 array<int,5> C{a,b,c,d,f};int base=0,inner=0;for(int j=1;j<5;j++)for(int i=0;i<j;i++){int v=rel(C[i],C[j]);if(v==1)base|=bit(i,j);if(v<0)inner|=bit(i,j);}
 for(int h=0;h<32;h++){int repl[6]={};for(int i=0;i<6;i++)for(int k=0;k<5;k++)repl[i]|=(C[k]==i?(h>>k&1):rel(i,C[k]))<<k;
  array<int,7> cap{};int cross=1023^inner;
  for(int e=cross;e;e=(e-1)&cross)if((e&1)&&charge[e])for(int con=inner;;con=(con-1)&inner){
   int g=base|con,g1=g^e;int before=hit[g|(h<<10)],after=hit[g1|(h<<10)];cap[0]=max(cap[0],(after-before)*charge[e]);
   for(int i=0;i<6;i++){int gain=hit[g|(repl[i]<<10)]-before,gain1=hit[g1|(repl[i]<<10)]-after;cap[i+1]=max(cap[i+1],(gain-gain1)*charge[e]);}if(!con)break;
  }
  if(*max_element(cap.begin(),cap.end())){for(int col:C)o<<col<<' ';o<<h;for(int v:cap)o<<' '<<v;o<<'\n';}
 }
}}
// The lower gain of correcting the distinguished pair is tested with exactly
// k independently marked tail vertices in a finite difference, as in the integral interpolation.
void write_pair(ofstream& out){for(int b:{1,2,5})for(int k=1;k<=4;k++)for(int h=0;h<1296;h++){
 int v=h,C[4],base=0,internal=0;for(auto&c:C){c=v%6;v/=6;}
 if(!is_sorted(C,C+k)||!is_sorted(C+k,C+4))continue;
 for(int j=0;j<4;j++)for(int i=0;i<j;i++){int t=rel(C[i],C[j]);if(t==1)base|=bit(i,j);if(t<0)internal|=bit(i,j);}
 int sgn=rel(0,b)?1:-1;int ranks=1;for(int i=0;i<k;i++)ranks*=4;
 for(int m=0;m<ranks;m++){
  int shifts[4]={},start=base,wild=internal,weight=1;
  for(int i=0;i<4;i++){int w=0;for(int r=0;r<2;r++){
   int t=rel(C[i],r?b:0),val=m>>(2*i+r)&1,bi=bit(i,4+r);
   if(t<0){if(i>=k)wild|=bi;else if(val)start|=bi;}
   else{if(t)start|=bi;if(i<k&&t!=val){shifts[i]|=bi;w++;}}
  }if(i<k)weight*=w;}
  if(!weight)continue;
  int worst=0;for(int s=wild;;s=(s-1)&wild){int g=start|s,ys[16],gs[16];gs[0]=g;
   for(int z=0;z<(1<<k);z++){if(z)gs[z]=gs[z&(z-1)]^shifts[__builtin_ctz(unsigned(z))];ys[z]=sgn*(hit[gs[z]|(1<<14)]-hit[gs[z]]);}
   for(int i=0;i<k;i++)for(int t=0;t<(1<<k);t++)if(t>>i&1)ys[t]-=ys[t^(1<<i)];
   worst=max(worst,-ys[(1<<k)-1]);if(!s)break;
  }if(worst){out<<b<<' '<<k<<' '<<m<<' '<<weight;for(int col:C)out<<' '<<col;out<<' '<<worst<<'\n';}
 }
}}
int main(int argc,char**argv){if(argc!=3)return 1;init();ofstream f(argv[1]),p(argv[2]);write_charge(f);write_pair(p);return 0;}
