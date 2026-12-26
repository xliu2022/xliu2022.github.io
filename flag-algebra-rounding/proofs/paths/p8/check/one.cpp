
#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using U=uint64_t;
using I=long long;
struct Rec{U bad,clean;unsigned group;int h;};
int fact[]={1,1,2,6,24,120,720,5040,40320};
constexpr int N=6;
constexpr int G=16;
I ceilq(I x,I y){return (x+y-1)/y;}
int pw(int x,int y){int a=1;for(int j=0;j<y;j++)a*=x;return a;}
int C(int x,int y){return x<y?0:fact[x]/fact[y]/fact[x-y];}
struct Word{
 int w[4];
 int p()const{return w[2]+w[3];}
};
vector<Word>a;
struct Item{
 int lab[9][4]={},num[9]={},k=0,v=0,b=0;
 I p=1,q=1;
 int mask=0,match=0;
 int p0[100],p1[100];
 Item(Rec r,int j){
  q=r.h;
  for(U z=r.clean;z;z>>=9){
   int w=(z&511)-1,x=w>>5;
   int l=2*((w>>2)&1)+((w&3)!=0);
   lab[x][l]++;num[x]++;k++;
  }
  int d[2]={};
  for(U z=r.bad;z;z>>=9){int w=(z&511)-1;d[(w&1)?0:1]++;}
  b=8*d[0]+d[1];q*=fact[d[0]]*fact[d[1]];
  for(int i=0;i<9;i++){
   int t=num[i];v+=t*t;
   if(i==0||i==j){
    q*=fact[N]/fact[N-t];
    for(int r=0;r<a.size();r++){
     int u=1;for(int l=0;l<4;l++)u*=C(a[r].w[l],lab[i][l]);
     (i?p1:p0)[r]=u;
    }
   }else if(t){
    q*=pw(t,t);
    for(int h:lab[i]){p*=pw(h,h);q*=fact[h];}
    if(!lab[i][0]||!lab[i][2]){
     mask|=1<<i;
     if(!lab[i][0])match|=1<<i;
    }
   }
  }
 }
};
int slot(int w){
 for(int i=0;i<9;i++)if((w&~(1<<i))==((1<<((i+8)%9))|(1<<((i+1)%9))))return i+1;
 return 0;
}
I cap[7][40][G];
int main(int argc,char**argv){
 ifstream in("mat91",ios::binary);Rec r;map<int,map<U,vector<Rec>>>all;
 while(in.read((char*)&r,sizeof r))all[r.group][r.bad].push_back(r);
 for(int i=0;i<=N;i++)for(int j=0;j<=N-i;j++)for(int k=0;k<=N-i-j;k++)a.push_back({i,j,k,N-i-j-k});
 int l,h;
 while(cin>>l>>h)for(I&v:cap[l][h])cin>>v;

 assert(all.size()==13 && a.size()==84);
 using Prob=array<int,10>;
 using Row=array<int,7>;
 using Map=map<Prob,vector<Row>>;
 auto push=[](vector<Row>& A,const Row& v){
  auto le=[](const Row&x,const Row&y){for(int i=0;i<=6;i++)if(x[i]>y[i])return false;return true;};
  for(auto&x:A)if(le(v,x))return;
  for(int i=A.size()-1;i>=0;i--)if(le(A[i],v))A[i]=A.back(),A.pop_back();
  A.push_back(v);
 };
 // Six draws in the two labels of the marked edge, one draw in every other label.
 for(auto&[group,A]:all){
  int j=group/80;
  vector<vector<Item>>terms;
  for(auto&[b,t]:A){
   terms.emplace_back();
   for(auto s:t)terms.back().emplace_back(s,j);
  }
  vector<Map> frontier(G);
  #pragma omp parallel
  {
   vector<Map> local(G);
   #pragma omp for schedule(dynamic)
   for(int w=0;w<512;w++)if(!(w&(1|(1<<j)))){
    vector<vector<Item>>rows;set<int>use;
    for(auto&s:terms){
     vector<Item>b;
     for(auto&t:s)if((w&t.mask)==t.match)b.push_back(t);
     if(!b.empty()){use.insert(b[0].b);rows.push_back(b);}
    }
    int g[4]={};for(int y=0;y<4;y++)g[y]=slot(w|(y&1)|((y>>1)<<j));
    for(int v=0;v<a.size();v++)for(int z=0;z<a.size();z++){
     int f=a[v].p(),e=a[z].p();
     Prob pr={};pr[g[0]]+=(N-f)*(N-e);pr[g[1]]+=f*(N-e);pr[g[2]]+=(N-f)*e;pr[g[3]]+=f*e;
     int val[56][G]={};
     for(auto&s:rows){
      int tot[G]={};
      for(auto&t:s){
       I mul=t.p*t.p0[v]*t.p1[z];if(!mul)continue;
       for(int h=0;h<G;h++){
        I term=ceilq(mul*cap[t.k][t.v][h],t.q);
        assert(term>=0&&term<10000000);
        tot[h]+=term;
       }
      }
      for(int h=0;h<G;h++)val[s[0].b][h]=max(val[s[0].b][h],tot[h]);
     }
     for(int h=0;h<G;h++){
      Row vs={};
      for(int i:use)vs[i/8+i%8]+=val[i][h];
      push(local[h][pr],vs);
     }
    }
   }
   #pragma omp critical
   for(int h=0;h<G;h++)for(auto&[p,V]:local[h])for(auto&row:V)push(frontier[h][p],row);
  }
  for(int h=0;h<G;h++)for(auto&[p,V]:frontier[h])for(auto&row:V){
   cout<<group<<" "<<h;
   for(int x:p)cout<<" "<<x;
   for(int x:row)cout<<" "<<x;
   cout<<"\n";
  }
  cerr<<"finished "<<group<<endl;
 }
}

