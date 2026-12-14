#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <vector>
using namespace std;
int main(){
  const int labels[10]={3,5,9,17,6,10,18,12,20,24};
  int a[6][6]={};
  for(auto [i,j]:{pair{0,1},pair{0,2},pair{0,5},pair{1,3},pair{4,5}})a[i][j]=a[j][i]=1;
  long long cnt[2][3]={};
  for(int code=0;code<1000000;code++){
    int g[6],seen=0,m=code;for(int& v:g){v=m%10;m/=10;seen|=1<<v;}
    int bad=0,which=-1;
    for(int j=1;j<6;j++)for(int i=0;i<j;i++)if(g[i]!=g[j]&&int(!(labels[g[i]]&labels[g[j]]))!=a[i][j]){
      bad++;int x=min(g[i],g[j]),y=max(g[i],g[j]);which=x==0&&y==7?0:x==0&&y==1?1:-1;
    }
    bool distinct=__builtin_popcount((unsigned)seen)==6;
    if(bad==0&&distinct&&(seen&1)){if(seen>>7&1)cnt[0][0]++;if(seen>>1&1)cnt[1][0]++;}
    if(bad==1&&which>=0)cnt[which][distinct?1:2]++;
  }
  cout<<"{\"placements\":1000000, \"missing\":["<<cnt[0][0]<<","<<cnt[0][1]<<","<<cnt[0][2]<<"], \"extra\":["<<cnt[1][0]<<","<<cnt[1][1]<<","<<cnt[1][2]<<"]}\n";
}
