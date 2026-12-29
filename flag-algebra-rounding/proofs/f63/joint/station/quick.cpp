// Exact host coefficients for the stationarity tests. Output is little-endian int64 on x86.
#include <array>
#include <algorithm>
#include <iostream>
#include <vector>
#include <fstream>
#include <cassert>
#include <cstdint>
#include <omp.h>
using namespace std;
int bit(int i,int j){return 1<<(max(i,j)*(max(i,j)-1)/2+min(i,j));}
struct Host{
 int64_t psi,cycle,flip[2][4][4],mass[2][6][6],hit[2][6][6],tri[4],rew[4][256];
};
int main(int argc,char**argv){
 assert(argc==3);
 array<int,6> x{0,1,2,3,4,5};int f[32768]{};
 do{int g=0;for(int e:{1,2,3,5,12,13,45})g|=bit(x[e/10],x[e%10]);f[g]=1;}while(next_permutation(x.begin(),x.end()));
 vector<int>masks[1024];
 for(int g=0;g<1024;g++)for(int i=0;i<32;i++)if(f[g+(i<<10)])masks[g].push_back(i);
 vector<int> graphs;ifstream fi(argv[1]);string s;
 while(fi>>s){int g=0;for(int i=0;i<28;i++)g|=!!((s[1+i/6]-63)&(32>>(i%6)))<<i;graphs.push_back(g);}
 assert(graphs.size()==12346);
 vector<Host> data(graphs.size());
 #pragma omp parallel for schedule(dynamic,4)
 for(int ix=0;ix<(int)graphs.size();ix++){
  int G=graphs[ix],a[8][8]{};Host&v=data[ix];
  for(int j=1;j<8;j++)for(int i=0;i<j;i++)a[i][j]=a[j][i]=!!(G&bit(i,j));
  for(int u=0;u<8;u++)for(int t=u+1;t<8;t++){
   int l[6],n=0,g=0;for(int h=0;h<8;h++)if(h!=u&&h!=t)l[n++]=h;
   for(int j=1;j<6;j++)for(int i=0;i<j;i++)g+=a[l[i]][l[j]]*bit(i,j);
   for(int aa=0;aa<6;aa++)for(int bb=0;bb<6;bb++)if(aa!=bb)for(int o:{0,1}){
    int r=l[aa],s=l[bb],i=o?t:u,j=o?u:t;
    auto upd=[&](int type,int p,int q){v.mass[type][p][q]++;v.hit[type][p][q]+=f[g];};
    upd(a[i][j],a[r][i]+2*a[r][j],a[s][i]+2*a[s][j]);
    for(int b=0;b<=1;b++){
     int h=b?a[i][s]+2*a[r][s]:a[r][s]+2*a[i][s];
     upd(a[r][i],4+b,h);upd(a[r][i],h,4+b);
     upd(a[r][s],4+b,5-b);v.mass[a[r][s]][4+b][4+b]++;
    }
    v.flip[a[r][s]][a[i][r]+2*a[i][s]][a[j][r]+2*a[j][s]]+=f[g]-f[g^bit(aa,bb)];
   }
  }
  for(int m=0;m<256;m++)if(__builtin_popcount(m)==5){
   int S[5],p=0,q=0,g=0;array<int,3> h{};
   for(int i=0;i<8;i++)if(m>>i&1)S[p++]=i;else h[q++]=i;
   for(int j=1;j<5;j++)for(int i=0;i<j;i++)g+=bit(i,j)*a[S[i]][S[j]];
   do{
    int tag=a[h[0]][h[1]]+2*a[h[0]][h[2]]+4*a[h[1]][h[2]];
    if(tag!=0&&tag!=1&&tag!=3&&tag!=7)continue;
    int d=__builtin_popcount(tag);v.tri[d]++;
    for(int k:masks[g]){
     int ok=1,ones=0,zeros=0;
     for(int i=0;i<5;i++){
       int y=a[S[i]][h[0]]+2*a[S[i]][h[1]]+4*a[S[i]][h[2]];
       ((k>>i&1)?ones:zeros)|=1<<y;
     }
     if(ones&zeros)continue;
     int free=255^(ones|zeros);
     for(int b=free;;b=(b-1)&free){v.rew[d][ones|b]++;if(!b)break;}
    }
   }while(next_permutation(h.begin(),h.end()));
  }
 }
 ofstream out(argv[2],ios::binary);out.write((char*)data.data(),sizeof(Host)*data.size());
 assert(out.good()&&sizeof(Host)==8*(2+32+144+4+1024));
}
