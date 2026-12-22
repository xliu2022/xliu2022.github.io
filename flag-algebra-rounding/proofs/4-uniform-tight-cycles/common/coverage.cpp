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
int main(int argc,char **argv){
 check(argc==2);int L=stoi(argv[1]);check(L==6||L==7);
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
 vector<vector<uint8_t>> listed(1<<15);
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
 vector<U> gs;
 while(getline(f,line)){U g=stoull(line);check(g<(U(1)<<35));gs.push_back(g);}
 check(gs.size()==(L==6?1175070:3117369));
 #pragma omp parallel for schedule(dynamic,1024)
 for(int i=0;i<int(gs.size());i++)check(ok(gs[i]));
 // Move each vertex to position 7. pext leaves the other six in increasing order.
 for(U g:gs)for(int i=0;i<7;i++){
  int b=extract_bits(g,keep[i]),t=extract_bits(g,rest[i]);
  auto &v=listed[rep[b]];check(!v.empty());
  for(int k:which[b])v[maps[k].lo[t&1023]|maps[k].hi[t>>10]]=1;
 }
 long long hits=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:hits)
 for(int task=0;task<int(bases.size())*64;task++){
  int h=bases[task/64],st=(task%64)<<14;
  for(int t=st;t<st+(1<<14);t++){
   U g=(U(t)<<15)|h;
   if(listed[h][t]){hits++;continue;}
   check(!ok(g));
  }
 }
 cout<<"L "<<L<<" cycle masks "<<forbidden.size()<<" bases "<<bases.size()<<" links "<<(bases.size()<<20)<<" covered legal "<<hits<<" missing 0, hosts "<<gs.size()<<"\n";
}
