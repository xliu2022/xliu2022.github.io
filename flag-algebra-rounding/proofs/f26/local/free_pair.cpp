// Sensitivity of U and each root replacement to a single erroneous free-free pair.
#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <vector>
using namespace std;
constexpr array<int,10> masks{3,5,9,17,6,10,18,12,20,24};
int rule(int a,int b){return a==b?-1:!(masks[a]&masks[b]);}
int bit(int a,int b){return (1<<(b*(b-1)/2+a));}
int target[32768];
int main(int argc,char**argv){
 if(argc!=2)return 1;array<int,6> p{0,1,2,3,4,5};
 auto pb=[](int a,int b){return a<b?bit(a,b):bit(b,a);};
 do{target[pb(p[0],p[1])|pb(p[0],p[2])|pb(p[0],p[5])|pb(p[1],p[3])|pb(p[4],p[5])]=1;}while(next_permutation(p.begin(),p.end()));
 ofstream dst(argv[1]);map<vector<int>,array<int,11>> table;
 for(int j:{1,7})for(int code=0;code<1000;code++){
   array<int,5> c{0,j,code%10,code/10%10,code/100};array<int,10> n{};for(int k=2;k<5;k++)n[c[k]]++;
   int fixed=0,wild=0,override[10]={},inside[10]={};
   for(int v=0;v<5;v++){for(int u=0;u<v;u++){int t=rule(c[u],c[v]);
      if(t<0)wild|=bit(u,v);if(t>0)fixed|=bit(u,v);}
      for(int h=0;h<10;h++){int t=rule(c[v],h);if(t<0)inside[h]|=1<<v;else if(t)override[h]|=1<<v;}
   }
   for(int head=0;head<4;head++){
      array<int,11> high{};for(int k=wild;;k=(k-1)&wild){
        int base=fixed|k;int d[32];for(int z=0;z<32;z++){int g=base|(z<<10);d[z]=target[g^1]-target[g];}
        for(int z=head;z<32;z+=4){high[0]=max(high[0],d[z]);for(int h=0;h<10;h++)high[h+1]=max(high[h+1],d[z]-d[override[h]|(z&inside[h])]);}
        if(!k)break;
      }
      vector<int> key{j,head};key.insert(key.end(),n.begin(),n.end());auto&row=table[key];for(int h=0;h<11;h++)row[h]+=high[h];
   }
 }
 for(auto&[key,v]:table){for(int w:key)dst<<w<<' ';for(int i=0;i<11;i++)dst<<v[i]<<(i==10?'\n':' ');}
}
