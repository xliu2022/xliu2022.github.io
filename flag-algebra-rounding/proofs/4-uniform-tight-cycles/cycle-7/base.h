// Independent completeness check. No canonical augmentation or cycle walks.
// On six positions use one representative per orbit, then all 2^20 links.
#include <bits/stdc++.h>
#include "bitops.h"
using namespace std;
using U=uint64_t;
void check(bool b){if(!b)throw runtime_error("coverage check failed");}
int id[128],sub[35];
vector<U> forbidden;
struct Map {int lo[1024],hi[1024];};
Map maps[720];
vector<int> which[32768];
int rep[32768];
U keep[7],rest[7];
vector<vector<int>> listed(1<<15);vector<U> gs;
void build(){
 int L=7;
 int n=0;
 for(int s=0;s<128;s++)if(__builtin_popcount(s)==4){id[s]=n;sub[n++]=s;}
 array<int,7> p={1,2,4,8,16,32,64};
 do{
  U g=0;for(int k=0;k<L;k++){
   int s=0;for(int i=0;i<4;i++)s|=p[(k+i)%L];
   g|=U(1)<<id[s];
  }forbidden.push_back(g);
 }while(next_permutation(p.begin(),p.end()));
 sort(forbidden.begin(),forbidden.end());forbidden.erase(unique(forbidden.begin(),forbidden.end()),forbidden.end());
 check(forbidden.size()==(L==6?420:360));
 auto ok=[](U g){for(U u:forbidden)if((g&u)==u)return false;return true;};

 vector<int>bases;fill(rep,rep+32768,INT_MAX);
 int pm=0;
 do{
  int bit[35];
  for(int j=0;j<35;j++){
   int z=0;for(int a=sub[j];a;a&=a-1)z|=p[__builtin_ctz(a)];
   bit[j]=1<<(id[z]-(j>=15?15:0));
  }
  int im[32768]={};
  for(int a=0;a<32768;a++){
   if(a)im[a]=im[a&(a-1)]|bit[__builtin_ctz(a)];
   if(im[a]<rep[a]){rep[a]=im[a];which[a].clear();}
   if(im[a]==rep[a])which[a].push_back(pm);
  }
  Map &M=maps[pm++];
  for(int a=1;a<1024;a++){
   M.lo[a]=M.lo[a&(a-1)]|bit[15+__builtin_ctz(a)];
   M.hi[a]=M.hi[a&(a-1)]|bit[25+__builtin_ctz(a)];
  }
 }while(next_permutation(p.begin(),p.begin()+6));
 check(pm==720);
 for(int i=0;i<32768;i++)if(i==rep[i]&&ok(i)){bases.push_back(i);listed[i].resize(1<<20);}
 for(int i=0;i<7;i++)for(int j=0;j<35;j++)((sub[j]>>i&1)?rest[i]:keep[i])|=U(1)<<j;
 ifstream f("hosts.csv");string line;getline(f,line);

 while(getline(f,line)){U g=stoull(line);check(g<(U(1)<<35));gs.push_back(g);}
 check(gs.size()==(L==6?1175070:3117369));
 #pragma omp parallel for schedule(dynamic,1024)
 for(int i=0;i<int(gs.size());i++)check(ok(gs[i]));
 // Move each vertex to position 7. pext leaves the other six in increasing order.
 for(int j=0;j<(int)gs.size();j++)for(int i=0;i<7;i++){ U g=gs[j];
  int b=extract_bits(g,keep[i]),t=extract_bits(g,rest[i]);
  auto &v=listed[rep[b]];check(!v.empty());
  for(int k:which[b])v[maps[k].lo[t&1023]|maps[k].hi[t>>10]]=j+1;
 }
}
int index7(U g){
 int b=g&32767,t=g>>15;Map &m=maps[which[b][0]];
 return listed[rep[b]][m.lo[t&1023]|m.hi[t>>10]]-1;
}
int pos3[128];U T[7];
void init(){
 build();
 int a=0;
 for(int t=0;t<128;t++)if(__builtin_popcount(t)==3){pos3[t]=a++;for(int i=0;i<7;i++)if(!(t>>i&1))T[i]|=U(1)<<pos3[t];}
}
int facet(int h,U link,int i){
 int u=extract_bits(link,T[i]);auto &p=maps[which[h][0]];
 return listed[rep[h]][p.lo[u&1023]|p.hi[u>>10]]-1;
}
