// Signed losses in the multilinear expansion over independently sampled probe vertices.
#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using Key=vector<int>;
constexpr array<int,10> colors{3,5,9,17,6,10,18,12,20,24};
int type(int a,int b){return a==b?-1:!(colors[a]&colors[b]);}
int bit(int i,int j){if(i>j)swap(i,j);return 1<<(j*(j-1)/2+i);}
int orbit[32768],delta_target[2][16384];
int main(int argc,char**argv){
 if(argc!=2)return 2;array<int,6> p{0,1,2,3,4,5};
 do{orbit[bit(p[0],p[1])|bit(p[0],p[2])|bit(p[0],p[5])|bit(p[1],p[3])|bit(p[4],p[5])]=1;}while(next_permutation(p.begin(),p.end()));
 for(int m=0;m<16384;m++)for(int t=0;t<2;t++)delta_target[t][m]=(2*t-1)*(orbit[m|16384]-orbit[m]);
 ofstream out(argv[1]);
 for(int marked:{1,2,3,4})for(int j:{7,1}){
  map<Key,int> table;
  for(int h=0;h<10000;h++){
   int rem=h,cls[4];for(int&i:cls){i=rem%10;rem/=10;}
   if(!is_sorted(cls,cls+marked))continue;
   int fixed=0,wild=0,tail_n[10]={};for(int a=0;a<4;a++){
    if(a>=marked)tail_n[cls[a]]++;
    for(int b=0;b<a;b++){int t=type(cls[a],cls[b]);if(t<0)wild|=bit(a,b);else if(t)fixed|=bit(a,b);}
   }
   vector<int> gs;for(int v=wild;;v=(v-1)&wild){gs.push_back(fixed|v);if(!v)break;}
   for(int raw=0;raw<256;raw++){
    int actual[4]={},ideal[4]={},internal[4]={},weight[4]={},base=0;bool ok=true;Key key{marked,j};
    for(int a=0;a<4;a++){
     int pat=(raw>>(2*a))&3;for(int r=0;r<2;r++){
      int v=(pat>>r)&1,t=type(r?j:0,cls[a]);if(t<0){t=v;if(a>=marked){internal[2*r]++;internal[2*r+1]+=v;}}
      if(a>=marked&&v!=t){ok=false;break;}
      if(a<marked&&v!=t)weight[a]++;
      if(v)actual[a]|=bit(4+r,a);if(t)ideal[a]|=bit(4+r,a);
     }
     if(!ok||(a<marked&&!weight[a])){ok=false;break;}
     if(a<marked){key.push_back(cls[a]);key.push_back(pat);}else base|=ideal[a];
    }
    if(!ok)continue;
    bool ordered=true;for(int a=1;a<marked;a++)if(cls[a]==cls[a-1]&&key[3+2*a]<key[1+2*a])ordered=false;
    if(!ordered)continue;
    key.insert(key.end(),tail_n,tail_n+10);key.insert(key.end(),internal,internal+4);
    int worst=-20;for(int g:gs){int loss=0;for(int s=0;s<(1<<marked);s++){
     int b=base|g;for(int a=0;a<marked;a++)b|=(s>>a&1)?actual[a]:ideal[a];
     int sign=(marked-__builtin_popcount((unsigned)s))%2?-1:1;loss-=sign*delta_target[type(0,j)][b];
    }worst=max(worst,loss);}
    if(worst)table[key]+=worst;
   }
  }
  for(auto&[key,v]:table)if(v){for(int x:key)out<<x<<' ';out<<v<<'\n';}
 }
}
