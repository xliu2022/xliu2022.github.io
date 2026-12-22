// Verify the 4+4 counting inequality. The only input is the seven-vertex list.
#include <bits/stdc++.h>
#include "bitops.h"
using namespace std;
using U=uint64_t;
static void check(bool v){if(!v)throw runtime_error("4+4 check");}
static int pc(U x){return __builtin_popcountll(x);}
static U bit(int i){return U(1)<<i;}
struct Labels{
 int n,a;
 vector<int> good,bad;
 Labels(int n,int a):n(n),a(a){
  for(int e=1;e<1<<n;e++)if(pc(e)==4){
   int k=pc(e&((1<<a)-1));
   if(k==2)good.push_back(e);
   if(k==1||k==3)bad.push_back(e);
  }
 }
};
const int N=1<<18;
struct Seven:Labels{
 vector<unsigned> allow;
 Seven(int a,const vector<U>& graphs):Labels(7,a),allow(N,0){
  check(good.size()==18&&bad.size()==16);
  vector<array<int,7>> orders;
  array<int,7> p={0,1,2,3,4,5,6};
  do{orders.push_back(p);}while(next_permutation(p.begin(),p.end()));
  #pragma omp parallel
  {
   vector<unsigned> local(N,0);
   #pragma omp for
   for(int j=0;j<5040;j++){
    U table[3][4096]={};int slot=0;
    for(int e=0;e<128;e++)if(pc(e)==4){
     int g=0;for(int v=0;v<7;v++)if(e&(1<<v))g|=1<<orders[j][v];
     U b=0;
     for(int i=0;i<18;i++)if(g==good[i])b=bit(i);
     for(int i=0;i<16;i++)if(g==bad[i])b=bit(i+18);
     int k=slot/12,r=slot%12;slot++;
     for(int x=0;x<1<<r;x++)table[k][x+(1<<r)]=table[k][x]|b;
    }
    for(U x:graphs){
     U g=table[0][x&4095]|table[1][(x>>12)&4095]|table[2][x>>24];
     local[g&(N-1)]|=g>>18;
    }
   }
   #pragma omp critical
   for(int j=0;j<N;j++)allow[j]|=local[j];
  }
 }
 // Relabel the 3+4 cross mask by all permutations within the two colors.
 vector<int> reps()const{
  vector<bool> seen(N,false);vector<int> res;
  for(int j=0;j<N;j++)if(!seen[j]){
   res.push_back(j);
   array<int,7> p={0,1,2,3,4,5,6};
   do{do{
    int c=0;
    for(int i=0;i<18;i++)if(j>>i&1){
     int s=0;for(int q=0;q<7;q++)if(good[i]>>q&1)s|=1<<p[q];
     int v=find(good.begin(),good.end(),s)-good.begin();check(v<18);c|=1<<v;
    }
    seen[c]=true;
   }while(next_permutation(p.begin()+3,p.end()));}while(next_permutation(p.begin(),p.begin()+3));
  }
  return res;
 }
};
int main(){
 ifstream f("hosts.csv");string line;getline(f,line);vector<U> G;
 while(getline(f,line))G.push_back(stoull(line));check(G.size()==11839);
 Seven left(3,G),right(4,G);Labels all(8,4);
 U mask[8]={},against[32]={};
 vector<vector<unsigned>> keep(8,vector<unsigned>(N));
 for(int v=0;v<8;v++){
  const auto& S=v<4?left:right;
  U bm=0;
  auto erase=[&](int x){return (x&((1<<v)-1))|((x>>(v+1))<<v);};
  // Deletion preserves the increasing order of the vertex bit masks.
  int c=0;
  for(int j=0;j<36;j++)if(!(all.good[j]>>v&1)){
   check(erase(all.good[j])==S.good[c++]);mask[v]|=bit(j);
  }
  c=0;
  for(int j=0;j<32;j++)if(!(all.bad[j]>>v&1)){
   check(erase(all.bad[j])==S.bad[c++]);bm|=bit(j);
  }
  for(int j=0;j<N;j++)keep[v][j]=unsigned(~bm|deposit_bits(S.allow[j],bm));
 }
 for(int i=0;i<32;i++){
  int e=all.bad[i],side=pc(e&15)==3?15:240;
  for(int j=0;j<36;j++){
   int m=e&all.good[j];
   if(pc(m)==1&&(side&m))against[i]|=bit(j);
  }
  check(pc(against[i])==9);
 }
 auto reps=left.reps();U full=bit(36)-1;
 long long tested=0,nonempty=0,eq=0;int worst=INT_MIN;
 #pragma omp parallel for schedule(dynamic,3) reduction(+:tested,nonempty,eq) reduction(max:worst)
 for(int i=0;i<(int)reps.size();i++){
  U g0=deposit_bits(reps[i],mask[3]);
  for(int l=0;l<N;l++){
   U g=g0|deposit_bits(l,full^mask[3]);
   unsigned possible=~0u;
   for(int v=0;v<8&&possible;v++)possible&=keep[v][extract_bits(g,mask[v])];
   tested++;nonempty+=(possible!=0);
   int val=-2*(36-pc(g));
   for(;possible;possible&=possible-1){
    int i=__builtin_ctz(possible);
    val+=3*max(0,pc(against[i]&g)-6);
   }
   eq+=val==0;worst=max(worst,val);
  }
 }
 cout<<"4+4 cases "<<tested<<" possible bad "<<nonempty<<" zero "<<eq<<" max "<<worst<<"\n";
 check(tested==2381LL*N&&worst==0);
}
