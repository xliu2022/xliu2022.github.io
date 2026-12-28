// For each of the three six-point markers, test every ordered embedding.
// No Python label lookups or representatives of the automorphisms.
#include <bits/stdc++.h>
using namespace std;
bool edge(int i,int j){int d=abs(i-j);return d==5||(i/5==j/5&&(d==1||d==4));}
int main(){
 const int S[4][6]={{0,1,2,3,4,5},{0,1,2,3,4,5},{0,1,2,3,6,7},{0,1,2,5,6,7}};
 string line;
 int n=0;
 while(cin>>line){
  assert(line[0]=='G'&&line.size()==6);++n;
  bool a[8][8]={};
  for(int j=1,k=0;j<8;j++)for(int i=0;i<j;i++,k++)a[i][j]=a[j][i]=(line[1+k/6]-63)>>(5-k%6)&1;
  int sum[4][10]={};
  for(int v=1;v<8;v++)for(int u=0;u<v;u++){
   int p[6],b=0,ec=0;
   for(int j=0;j<8;j++)if(j!=u&&j!=v){for(int i=0;i<b;i++)ec+=a[j][p[i]];p[b++]=j;}
   if(ec!=6&&ec!=7)continue;
   do{
    for(int t=(ec==6?0:3);t<(ec==6?3:4);t++){
     bool ok=true;
     for(int i=1;i<6&&ok;i++)for(int j=0;j<i;j++)if(a[p[i]][p[j]]!=edge(S[t][i],S[t][j])){ok=false;break;}
     if(!ok)continue;
     auto color=[&](int x){
      int ans=-1;
      for(int i=0;i<10;i++){
       bool fit=true;
       for(int j=0;j<(t?6:5);j++)if(i!=S[t][j]&&a[p[j]][x]!=edge(i,S[t][j]))fit=false;
       if(fit){assert(ans==-1);ans=i;}
      }
      return ans;
     };
     int i=color(u),j=color(v);
     sum[t][4]+=i<0&&j<0;++sum[t][0];sum[t][1]+=(i<0)+(j<0);
     if(i<0||j<0)continue;
     sum[t][2]+=i!=j&&edge(i,j)!=a[u][v];
     if(i!=j && edge(i,j)!=a[u][v]){
      int k=abs(i%5-j%5);k=min(k,5-k)+5*(i/5!=j/5);
      ++sum[t][5+(k<5?k-1:k-3)];
     }
     sum[t][3]+=i==j?9:-1;
    }
   }while(next_permutation(p,p+6));
  }
  for(int t=0;t<4;t++)for(int x:sum[t]){
   int d=t==3?4:2;assert(x%d==0);cout<<x/d<<" ";
  }
  cout<<"\n";
 }
 assert(n==12346);
}
