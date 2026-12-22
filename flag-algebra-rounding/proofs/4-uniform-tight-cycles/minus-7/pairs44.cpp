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
 vector<unsigned> allow; vector<array<unsigned short,16>> pair=vector<array<unsigned short,16>>(N);
 Seven(int a,const vector<U>& graphs):Labels(7,a),allow(N,0){
  check(good.size()==18&&bad.size()==16);
  vector<array<int,7>> orders;
  array<int,7> p={0,1,2,3,4,5,6};
  do{orders.push_back(p);}while(next_permutation(p.begin(),p.end()));
  #pragma omp parallel
  {
   vector<unsigned> local(N,0); vector<array<unsigned short,16>> tw(N);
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
     for(unsigned b=g>>18;b;b&=b-1)tw[g&(N-1)][__builtin_ctz(b)]|=g>>18;
    }
   }
   #pragma omp critical
   for(int j=0;j<N;j++){allow[j]|=local[j];for(int k=0;k<16;k++)pair[j][k]|=tw[j][k];}
  }
 }
 // Cross-check singleton and pair tables directly from all maps of D7 to seven positions.
 // Monotonicity permits setting every unrequested four-tuple to a nonedge.
 void direct() const{
  vector<array<unsigned short,16>> no(N);
  unsigned symbols[7];
  for(unsigned x=0;x<823543;x++){ // 7^7
   unsigned z=x;for(int i=0;i<7;i++){symbols[i]=1u<<(z%7);z/=7;}
   int g=0;unsigned b=0;bool possible=true;
   for(int i=0;i<6;i++){
    int e=0;for(int l=0;l<4;l++)e|=symbols[(i+l)%7];
    if(pc(e)!=4){possible=false;break;}
    auto it=find(good.begin(),good.end(),e);
    if(it!=good.end()){g|=1<<(it-good.begin());continue;}
    auto q=find(bad.begin(),bad.end(),e);
    if(q==bad.end()){possible=false;break;}
    b|=1u<<(q-bad.begin());
   }
   if(!possible||pc(b)>2)continue;
   for(int i=0;i<16;i++)for(int j=0;j<16;j++)
    if((b&~(bit(i)|bit(j)))==0)no[g][i]|=1u<<j;
  }
  for(int k=1;k<N;k*=2)for(int g=0;g<N;g++)if(g&k)
   for(int j=0;j<16;j++)no[g][j]|=no[g^k][j];
  for(int g=0;g<N;g++)for(int i=0;i<16;i++){
    check((no[g][i]^pair[g][i])==65535);
    check(((allow[g]>>i)&1)==((pair[g][i]>>i)&1));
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
struct Solver{
 unsigned adj[32],w[32];int best=0;unsigned win=0;
 // A second decision procedure. Incompatible vertices cannot both be used.
 bool within(unsigned set,int cap) const{
  int sum=0;unsigned x=0,y=0;
  for(unsigned s=set;s;s&=s-1){
   int i=__builtin_ctz(s);sum+=w[i];
   if(set&~adj[i]){x=1u<<i;unsigned b=set&~adj[i];y=b&-b;}
  }
  if(sum<=cap)return true;
  return x && within(set^x,cap) && within(set^y,cap);
 }
 void go(unsigned poss,int sum,int tot,unsigned taken){
  while(poss&&sum+tot>best){
   int i=__builtin_ctz(poss);poss&=poss-1;tot-=w[i];
   unsigned other=poss&adj[i];
   int v=tot;for(unsigned b=poss&~other;b;b&=b-1)v-=w[__builtin_ctz(b)];
   go(other,sum+w[i],v,taken|(1u<<i));
  }
  if(sum>best){best=sum;win=taken;}
 }
};
int main(int argc,char**argv){
 ifstream f("hosts.csv");string line;getline(f,line);vector<U> G;
 while(getline(f,line))G.push_back(stoull(line));check(G.size()==100349);
 Seven left(3,G),right(4,G);Labels all(8,4);
 left.direct();right.direct();cout<<"both compatibility tables match direct D7 tests"<<endl;
 U bm2[8]={};int id[8][32]; U mask[8]={},against[32]={};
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
  bm2[v]=bm;for(int j=0;j<32;j++)id[v][j]=pc(bm&(bit(j)-1));for(int j=0;j<N;j++)keep[v][j]=unsigned(~bm|deposit_bits(S.allow[j],bm));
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
 check(reps.size()==2381);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)reps.size();i++){
  U g0=deposit_bits(reps[i],mask[3]);
  for(int l=0;l<N;l++){
   U g=g0|deposit_bits(l,full^mask[3]);
   unsigned possible=~0u;int m=36-pc(g);
   for(int v=0;v<8&&possible;v++)possible&=keep[v][extract_bits(g,mask[v])];
   if(!possible)continue;
   int sum=0;unsigned p=0; Solver sol;
   for(;possible;possible&=possible-1){
    int j=__builtin_ctz(possible);int u=5*pc(against[j]&g)-27;if(u<=0)continue;
    sum+=u;sol.w[j]=u;p|=1u<<j;
   }
   if(sum<=6*m)continue;
   for(unsigned a=p;a;a&=a-1){
    int j=__builtin_ctz(a);unsigned v=p;
    for(int q=0;q<8;q++)if((bm2[q]>>j)&1){
     int c=extract_bits(g,mask[q]);unsigned k=(q<4?left:right).pair[c][id[q][j]];
     v&=~bm2[q]|deposit_bits(k,bm2[q]);
    }
    check(v&(1u<<j));sol.adj[j]=v;
   }
   sol.go(p,0,sum,0);
   check(sol.best<=6*m && sol.within(p,6*m));
  }
 }
 cout<<"4+4 inequality verified for "<<reps.size()*N<<" cases."<<endl;
}
