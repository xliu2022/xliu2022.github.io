// Enumerate saturated pair-covered templates, K4- and tight C5 forbidden.
// Deleting a minimum-degree vertex gives an 8-parent. The extra link has
// to cover every pair missed in the parent. Constraints from all 3/4-sets
// of the parent are imposed as capacities on this link.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using M=unsigned __int128;using U=uint64_t;
int pc(M x){return __builtin_popcountll(U(x))+__builtin_popcountll(U(x>>64));}
int lo(M x){return U(x)?__builtin_ctzll(U(x)):64+__builtin_ctzll(U(x>>64));}
int pid(int j,int i){return j<i?pid(i,j):j*(j-1)/2+i;}
int id(int k,int j,int i){if(k<j)swap(k,j);if(j<i)swap(j,i);if(k<j)swap(k,j);return k*(k-1)*(k-2)/6+pid(j,i);}
M edge(int i,int j,int k){return M(1)<<id(i,j,k);}
M S[512],P[36],inc[9];
int vp[28],ls[256];array<int,3>E[84];
vector<int> Q[10][6],at[28];
void setup(){
 for(int k=0;k<9;k++)for(int j=0;j<k;j++)for(int i=0;i<j;i++){
  M a=edge(i,j,k);E[id(i,j,k)]={i,j,k};int b=1<<i|1<<j|1<<k;
  for(int t=0;t<512;t++)if((t&b)==b)S[t]|=a;
  for(int v:{pid(i,j),pid(i,k),pid(j,k)})P[v]|=a;
  for(int v:{i,j,k})inc[v]|=a;
 }
 for(int t=0;t<512;t++){
  int p=pc(t);if(p<=5)for(int n=1;n<=9;n++)if(t<(1<<n))Q[n][p].push_back(t);
  if(t<256){ls[t]=int(S[t|256]>>56);
    if(p==2)vp[lo(ls[t])]=t;
    if(p==3||p==4)for(int x=ls[t];x;x&=x-1)at[lo(x)].push_back(t);
  }
 }
}
M canon(M h,int n){
 int p[9]{},d[9]{},b[9]{};array<int,8> a[9]{};
 for(int i=0;i<n;i++)d[i]=pc(inc[i]&h);
 for(int i=0;i<n;i++){
  p[i]=i;int k=0;for(int j=0;j<n;j++)if(j!=i)a[i][k++]=32*pc(P[pid(i,j)]&h)+d[j];
  sort(a[i].begin(),a[i].begin()+n-1);
 }
 sort(p,p+n,[&](int i,int j){return a[i]<a[j]||(a[i]==a[j]&&i<j);});
 M best=~M(0);
 for(;;){
  for(int i=0;i<n;i++)b[p[i]]=i;
  M m=0;for(M x=h;x;x&=x-1){auto [i,j,k]=E[lo(x)];m|=edge(b[i],b[j],b[k]);}
  best=min(best,m);
  int i=0;while(i<n){int j=i+1;while(j<n&&a[p[i]]==a[p[j]])j++;
   if(next_permutation(p+i,p+j))break;
   i=j;
  }
  if(i==n)break;
 }
 return best;
}
M available(M h,int n){
 M av=S[(1<<n)-1]^h;
 for(int p:{4,5})for(int t:Q[n][p]){
  int c=pc(h&S[t]);assert(c<=2*(p-3));if(c==2*(p-3))av&=~S[t];
 }
 return av;
}
struct Search{
 vector<M> ans[10];long long reach=0,full=0,checked=0,hits=0;
 U g,old;int maxD,deg[8],cap[256];
 void visit(int l,int left,int touched,int addable){
  int d=pc(l);if(d>maxD)return;
  if(!addable && touched==255){
   bool ok=true;
   for(int i=0;i<8&&ok;i++)if(d>deg[i]+pc(l&int(inc[i]>>56)))ok=false;
   if(ok){
    checked++;
    int poss=((1<<28)-1)^l;U av=old;
    for(int p:{3,4})for(int t:Q[8][p]){
      if(pc(l&ls[t])==cap[t]){poss&=~ls[t];av&=~U(S[t]);}
    }
    assert(!poss);if(!av){
     M h=M(g)|(M(l)<<56);full++;
     assert(!available(h,9));
     ans[9].push_back(canon(h,9));
    }
   }
  }
  if(d==maxD)return;
  for(;left;left&=left-1){
   int b=lo(left),x=l|(1<<b),w=addable^(1<<b);bool ok=true;
   for(int t:at[b]){
     int e=pc(x&ls[t]);
     if(e>cap[t]){ok=false;break;}
     if(e==cap[t])w&=~ls[t];
   }
   if(ok)visit(x,w&left&(left-1),touched|vp[b],w);
  }
 }
 void run(U h,bool nine){
  g=h;int v=0,miss=0,touched=0;
  for(U x=h;x;x&=x-1){auto [i,j,k]=E[lo(x)];v|=1<<i|1<<j|1<<k;}
  for(int i=0;i<28;i++)if(!(h&P[i])){miss|=1<<i;touched|=vp[i];}
  if(v&&!(miss&ls[v])){
   int n=pc(v);
   M f=0;
   for(U x=h;x;x&=x-1){auto [i,j,k]=E[lo(x)];f|=edge(pc(v&((1<<i)-1)),pc(v&((1<<j)-1)),pc(v&((1<<k)-1)));}
   if(!available(f,n))ans[n].push_back(canon(f,n));
  }
  if(!nine)return;
  maxD=pc(h)/2;if(pc(miss)>maxD)return;
  for(int i=0;i<8;i++)deg[i]=pc(h&inc[i]);
  int left=((1<<28)-1)^miss;
  for(int p:{3,4})for(int t:Q[8][p]){
    int c=cap[t]=2*(p-2)-pc(h&S[t]);
    int u=pc(miss&ls[t]);if(u>c)return;
    if(u==c)left&=~ls[t];
  }
  reach++;old=U(available(h,8));visit(miss,left,touched,left);
 }
};
int main(int argc,char**argv){
 setup();vector<U> src;U h;ifstream in(argv[1],ios::binary);
 while(in.read((char*)&h,8))src.push_back(h);assert(src.size()==5704357);
 vector<M> total[10];long long num=0,vis=0,count=0;
 #pragma omp parallel reduction(+:num,vis,count)
 {
 Search s;
 #pragma omp for schedule(dynamic,256)
 for(int i=0;i<int(src.size());i++){if(!(i%262144))cerr<<"parent index "<<i<<endl;s.run(src[i],argc<3);}
 #pragma omp critical
 for(int n=3;n<=9;n++)total[n].insert(total[n].end(),s.ans[n].begin(),s.ans[n].end());
 num+=s.reach;vis+=s.checked;count+=s.full;
 }
 cerr<<"valid mandatory link "<<num<<" pair-covered with saturated link "<<vis<<" maximal "<<count<<endl;
 for(int n=3;n<=9;n++){
  auto& t=total[n];sort(t.begin(),t.end());t.erase(unique(t.begin(),t.end()),t.end());
  cerr<<n<<" "<<t.size()<<" types"<<endl;
  for(auto y:t)cout<<n<<" "<<U(y>>64)<<" "<<U(y)<<"\n";
 }
 return 0;
}
