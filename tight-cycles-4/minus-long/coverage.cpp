// Cross-check coverage without using canonical deletion or the walk test of screen.cpp.
// Fix any representative on the first six positions, then try every labelled link.
#include <bits/stdc++.h>
#include "bitops.h"
using namespace std;
using U=uint64_t;
void check(bool b){if(!b)throw runtime_error("host coverage");}
int pos4[128],sub[35];
struct Path{
 int link[128]={};
 explicit Path(U h){
  for(;h;h&=h-1){
   int s=sub[__builtin_ctzll(h)];
   for(int i=s;i;i&=i-1)link[s-(i&-i)]|=i&-i;
  }
 }
 // Remaining freely chosen letters, then two forced letters u,v.
 bool step(int a,int b,int c,int r,int u,int v)const{
  int L=link[a|b|c];
  if(!r)return (L&u)&&(link[b|c|u]&v);
  for(;L;L&=L-1)if(step(b,c,L&-L,r-1,u,v))return true;
  return false;
 }
 bool admits(int j)const{
  for(int a=1;a<128;a*=2)for(int b=1;b<128;b*=2)if(a!=b)
   for(int c=1;c<128;c*=2)if(c!=a&&c!=b&&step(a,b,c,j-3,a,b))return true;
  return false;
 }
 int allowed()const{return (!admits(9))+2*(!admits(11));}
};
int main(){
 int n=0;
 for(int s=0;s<128;s++)if(__builtin_popcount(s)==4){pos4[s]=n;sub[n++]=s;}
 vector<int> six(1<<15,-1),bases;
 vector<vector<uint8_t>> listed(1<<15);
 array<int,7> p={1,2,4,8,16,32,64};
 auto permute=[&](int s){
  int v=0;for(int k=0;k<7;k++)if(s>>k&1)v|=p[k];return U(1)<<pos4[v];
 };
 for(int h=0;h<(1<<15);h++)if(six[h]==-1){
  int ok=Path(h).allowed();
  if(ok){bases.push_back(h);listed[h].resize(1<<20);}
  do{
   int m=0;for(int t=h;t;t&=t-1)m|=permute(sub[__builtin_ctz(t)]);
   six[m]=ok;
  }while(next_permutation(p.begin(),p.begin()+6));
 }
 ifstream f("hosts.csv");string s;getline(f,s);
 vector<U> graphs;vector<int> tags;
 while(getline(f,s)){
  replace(s.begin(),s.end(),',',' ');istringstream in(s);
  U g;int x,y;in>>g>>x>>y;
  check(in&&g<(U(1)<<35)&&(x||y));
  graphs.push_back(g);tags.push_back(x+2*y);
 }
 check(graphs.size()==11839);
 #pragma omp parallel for schedule(dynamic,8)
 for(size_t i=0;i<graphs.size();i++)check(Path(graphs[i]).allowed()==tags[i]);
 do{
  U table[3][4096]={};
  for(int j=0;j<35;j++){
   U val=permute(sub[j]);int w=j%12;
   for(int a=0;a<(1<<w);a++)table[j/12][a+(1<<w)]=val|table[j/12][a];
  }
  for(int j=0;j<(int)graphs.size();j++){
   U g=graphs[j],v=table[0][g&4095]|table[1][(g>>12)&4095]|table[2][g>>24];
   int h=v&32767;if(!listed[h].empty())listed[h][v>>15]=tags[j];
  }
 }while(next_permutation(p.begin(),p.end()));
 U keep[6]={};
 for(int i=0;i<6;i++)for(int j=0;j<35;j++)if(!(sub[j]>>i&1))keep[i]|=U(1)<<j;
 long long hits=0,rejected=0;
 #pragma omp parallel for reduction(+:hits,rejected) schedule(dynamic,1)
 for(int task=0;task<int(bases.size())*64;task++){
  int h=bases[task/64],st=(task%64)<<14;
  for(int t=st;t<st+(1<<14);t++){
   U g=(U(t)<<15)|h;
   if(listed[h][t]){hits++;continue;}
   int ok=six[h];
   for(int v=0;ok&&v<6;v++)ok&=six[extract_bits(g,keep[v])];
   if(ok){rejected++;check(!(ok&Path(g).allowed()));}
  }
 }
 cout<<"second enumeration: "<<bases.size()<<" bases, "<<(bases.size()<<20)
     <<" links, listed "<<hits<<", remaining DFS tests "<<rejected<<", missing 0\n";
}
