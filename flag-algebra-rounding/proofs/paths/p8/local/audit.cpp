// Reverse check: label every vertex of a path, then identify the error graph.
// A digit 9 denotes one extra point independently of labels.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
using Pair=pair<int,int>;
using Rows=map<string,int>;
char ch(int a){assert(0<=a&&a<16);return "0123456789abcdef"[a];}
int main(){
 Rows total;
 long long count=0;
 #pragma omp parallel
 {
 Rows rows;
 long long seen=0;
 #pragma omp for schedule(dynamic,500)
 for(int code=0;code<4782969+8*531441;code++){
  int ext=code<4782969?-1:(code-4782969)/531441;
  int v=ext<0?code:(code-4782969)%531441;
  int c[8];bool first=true;
  for(int i=0;i<8;i++){
   if(i==ext)c[i]=9;
   else if(first){c[i]=0;first=false;}
   else{c[i]=v%9;v/=9;}
  }
  assert(!v);seen++;
  Pair E[28];int m=0;bool third=true;
  for(int i=0;i<8;i++)if(i!=ext)for(int j=i+1;j<8;j++)if(j!=ext&&c[i]!=c[j]){
   int d=abs(c[i]-c[j]);
   if((d==1||d==8)!=(j==i+1)){
    E[m++]={i,j}; if(d%3)third=false;
   }
  }
  if(!m&&ext>=0){
   for(int k=0;k<9;k++){
    string s="N"+string(18,'0');
    for(int t=0;t<8;t++)if(t!=ext){
     int p=(c[t]+k)%9;s[1+p]++;if(abs(t-ext)==1)s[10+p]++;
    }
    rows[s]=1;
   }
  }
  if(!m||(!third&&m>6)||(ext>=0&&m>3))continue;
  int nm=0;
  auto disjoint=[&](int i,int j){
   return E[i].first!=E[j].first&&E[i].first!=E[j].second&&E[i].second!=E[j].first&&E[i].second!=E[j].second;
  };
  for(int i=0;i<m;i++)for(int j=0;j<i;j++)nm+=disjoint(i,j);
  for(int i=0;i<m;i++)for(int flip=0;flip<2;flip++){
   int x=flip?E[i].second:E[i].first,y=flip?E[i].first:E[i].second;
   int sign=(c[y]-c[x]+9)%9<=4?1:-1;
   int a[8];for(int p=0;p<8;p++)a[p]=p==ext?9:(9+sign*(c[p]-c[x]))%9;
   auto emit=[&](char kind,vector<int> r){
    int n=r.size(),mask=0;string s;s+=kind;s+=ch(a[y]);
    for(int u:r)mask|=1<<u;
    for(int j=0;j<n;j++)for(int k=j+1;k<n;k++)s+=ch(abs(r[j]-r[k])==1);
    for(int j=2;j<n;j++)s+=ch(a[r[j]]);
    if(kind=='Z'){
     for(int j=0;j<9;j++){
      string t;
      for(int q=0;q<8;q++)if(!(mask>>q&1)&&a[q]==j){
       int u=0;
       for(int f=0;f<4;f++)if(abs(r[f]-q)==1&&a[r[f]]%3==j%3)u|=1<<f;
       t+=ch(u);
      }
      sort(t.begin(),t.end());s+=t+"-";
     }
     int &z=rows[s];if(!z||z>nm)z=nm;
     return;
    }
    string t(9,'0'),d(kind=='X'?9:kind=='S'||kind=='B'?2:0,'0');
    for(int q=0;q<8;q++)if(!(mask>>q&1)){
     t.at(a[q])++;
     if(kind=='X'&&abs(q-ext)==1)d.at(a[q])++;
     if(d.size()==2)for(int f=0;f<2;f++)if(a[r[f]]==a[q]&&abs(r[f]-q)==1)d[f]++;
    }
    rows[s+t+d]=1;
   };
   if(m==1){if(ext>=0)emit('X',{x,y,ext});else emit('B',{x,y});}
   int other=0;
   for(int j=0;j<m;j++)if(i!=j)other|=(1<<E[j].first)|(1<<E[j].second);
   other&=~((1<<x)|(1<<y));
   if(__builtin_popcount(other)==1){
    int k=__builtin_ctz(other);
    if(ext>=0)emit('T',{x,y,k,ext});else emit('S',{x,y,k});
   }
   if(ext<0&&nm)for(int j=0;j<m;j++)if(disjoint(i,j)){
    auto [u,t]=E[j];
    if(third){if(a[t]<a[u])swap(u,t);emit('Z',{x,y,u,t});}
    if(other==((1<<u)|(1<<t))){emit('M',{x,y,u,t});emit('M',{x,y,t,u});}
   }
  }
 }
 #pragma omp critical
 {
  count+=seen;
  for(auto &[s,k]:rows){int&v=total[s];if(!v||v>k)v=k;}
 }
 }
 cerr<<"independent path strings "<<count<<" keys "<<total.size()<<endl;
 for(auto &[k,v]:total)cout<<k<<" "<<v<<"\n";
}
