// Enumerate any possible violation by fixing its two highest scoring facets.
#include "base.h"
using Z=__int128_t;
string str(Z v){if(v<0)return "-"+str(-v);return v>=10?str(v/10)+char('0'+int(v%10)):string(1,'0'+int(v));}
struct Face{int host,link;};
struct Pair{int b;Face x,y;};
int main(int argc,char**argv){
 check(argc==3);init();
 vector<Z>a(gs.size()+1);
 ifstream f(argv[1],ios::binary);check(bool(f.read((char*)&a[1],gs.size()*sizeof(Z))));check(f.peek()==EOF);
 Z den=Z(5040)*10000000*10000000;
 int ub=stoi(argv[2]);check(ub>=500000000&&ub<=520000000);
 Z goal=(den/1000000000)*ub*8;
 Z mx=*max_element(a.begin()+1,a.end());
 for(auto v:a)check(v<=den*1000&&v>=-den*1000);
 vector<vector<Face>> c(32768);int hi=0;
 // For each possible largest face we put one of its vertices last.
 // For the second face take all placements of its link on the common six-set.
 for(int j=1;j<int(a.size());j++)if(7*a[j]+mx>goal){
  ++hi;U g=gs[j-1];
  for(int k=0;k<7;k++){
   int u=extract_bits(g,keep[k]),s=extract_bits(g,rest[k]);
   for(int p:which[u]){
    int t=maps[p].lo[s&1023]|maps[p].hi[s>>10];
    check(listed[rep[u]][t]==j);
    c[rep[u]].push_back({j,t});
   }
  }
 }
 vector<Pair> jobs;
 for(int b=0;b<32768;b++)if(c[b].size()){
  auto &d=c[b];sort(d.begin(),d.end(),[](auto &x,auto &y){return x.link<y.link;});
  d.erase(unique(d.begin(),d.end(),[](auto &x,auto &y){return x.link==y.link;}),d.end());
  for(auto x:d)for(auto y:d)if(x.link<=y.link&&a[x.host]+a[y.host]+6*min(a[x.host],a[y.host])>goal)
    jobs.push_back({b,x,y});
 }
 cout<<"first-two screen: threshold "<<ub<<" / 1000000000; eligible faces "<<hi<<" jobs "<<jobs.size()<<", mixed completions "<<jobs.size()*32768ULL<<endl;
 int mixed[6]={};
 for(int mask=0,i=0;mask<64;mask++)if(__builtin_popcount(mask)==2){
  for(int k=0;k<6;k++)if(!(mask&(1<<k)))mixed[k]|=1<<i;
  i++;
 }
 long long hits=0,full=0;
 Z best=0;array<int,4> bestrow{};
 #pragma omp parallel for schedule(dynamic,2) reduction(+:hits,full)
 for(int j=0;j<(int)jobs.size();j++){
  auto [b,x,y]=jobs[j];U g=U(b)|(U(x.link)<<15);
  int ids[6][1024];
  for(int i=0;i<6;i++){
   int b6=extract_bits(g,keep[i]);int p=which[b6][0];
   int lo=extract_bits(y.link,T[i]&1048575);
   for(int t=0;t<1024;t++)
    ids[i][t]=listed[rep[b6]][maps[p].lo[lo]|maps[p].hi[t]];
  }
  Z cur=0;int arg=0;
  for(int z=0;z<32768;z++){
   Z sum=a[x.host]+a[y.host];bool ok=true;
   for(int k=0;k<6;k++){
    int t=ids[k][extract_bits(z,mixed[k])];
    if(!t){ok=false;break;}
    sum+=a[t];
   }
   if(ok){full++;if(sum>goal)hits++;if(sum>cur){cur=sum;arg=z;}}
  }
  #pragma omp critical
  if(cur>best){best=cur;bestrow={b,x.link,y.link,arg};}
 }
 cout<<"legal completions with multiplicities "<<full<<", violations "<<hits<<"\n";
 cout<<"screened maximum "<<str(best)<<"/"<<str(8*den)<<" = "<<setprecision(16)<<double(best)/double(8*den)<<" at";
 for(int v:bestrow)cout<<' '<<v;
 cout<<endl;check(hits==0);cout<<"PASS. Universal upper bound "<<ub<<"/1000000000\n";
}
