// Fix one free erroneous pair and a disjoint root pair. The other two probe roots attach correctly.
#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <vector>
using namespace std;
constexpr array<int,10> masks{3,5,9,17,6,10,18,12,20,24};
int rule(int i,int j){return i==j?-1:!(masks[i]&masks[j]);}
int bit(int a,int b){if(a>b)swap(a,b);return 1<<(b*(b-1)/2+a);}
int targets[32768],Y[2][16384];
int main(int argc,char**argv){
 if(argc!=2)return 1;array<int,6> p{0,1,2,3,4,5};
 do{targets[bit(p[0],p[1])|bit(p[0],p[2])|bit(p[0],p[5])|bit(p[1],p[3])|bit(p[4],p[5])]=1;}while(next_permutation(p.begin(),p.end()));
 for(int i=0;i<2;i++)for(int g=0;g<16384;g++)Y[i][g]=(2*i-1)*(targets[g|16384]-targets[g]);
 ofstream out(argv[1]);map<vector<int>,int> table;
 for(int j:{1,7})for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int code=0;code<100;code++){
  int c[4]={a,b,code%10,code/10},s=0,wild=0;
  for(int v=0;v<4;v++)for(int u=0;u<v;u++){int t=rule(c[u],c[v]);if(t<0)wild|=bit(u,v);if(t>0)s|=bit(u,v);}
  for(int h=0;h<16;h++){
   int worst=0;
   for(int z=0;z<16;z++){
    int conn=0;bool ok=true;int pat=h|(z<<4);
    for(int v=0;v<4;v++)for(int k=0;k<2;k++){
      int t=rule(k?j:0,c[v]),x=pat>>(2*v+k)&1;
      if(v>=2&&t>=0&&x!=t)ok=false;if(x)conn|=bit(v,4+k);
    }
    if(!ok)continue;for(int w=wild;;w=(w-1)&wild){int g=s|w|conn;worst=max(worst,Y[rule(0,j)][g]-Y[rule(0,j)][g^1]);if(!w)break;}
   }
   if(worst){vector<int> key{j,a,b,h};for(int i=0;i<10;i++)key.push_back((c[2]==i)+(c[3]==i));table[key]+=worst;}
  }
 }
 for(auto&[k,w]:table){for(int z:k)out<<z<<' ';out<<w<<'\n';}
}
