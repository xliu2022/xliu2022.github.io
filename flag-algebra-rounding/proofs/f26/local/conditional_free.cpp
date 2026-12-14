// Conditional one-free-pair losses. Tail root bits remain coupled to their shared color probabilities.
#include <algorithm>
#include <array>
#include <fstream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
using namespace std;
constexpr array<int,10> labels{3,5,9,17,6,10,18,12,20,24};
int rule(int i,int j){return i==j?-1:!(labels[i]&labels[j]);}
int bit(int i,int j){if(i>j)swap(i,j);return 1<<(j*(j-1)/2+i);}
int F[32768];
int main(int argc,char**arg){
 if(argc!=2)return 1;array<int,6> p{0,1,2,3,4,5};
 do{F[bit(p[0],p[1])|bit(p[0],p[2])|bit(p[0],p[5])|bit(p[1],p[3])|bit(p[4],p[5])]=1;}while(next_permutation(p.begin(),p.end()));
 vector<array<int,10>> sym;array<int,5> perm{0,1,2,3,4};do{array<int,10> g{};for(int c=0;c<10;c++){
   int t=0;for(int i=0;i<5;i++)if(labels[c]>>i&1)t|=1<<perm[i];g[c]=find(labels.begin(),labels.end(),t)-labels.begin();}if(!g[0])sym.push_back(g);
 }while(next_permutation(perm.begin(),perm.end()));
 map<vector<int>,array<int,2>> table;ofstream out(arg[1]);
 for(int a=0;a<10;a++)for(int b=a+1;b<10;b++)for(int head=0;head<4;head++){
  tuple<int,int,int> key{a,b,head};bool repr=true;for(auto g:sym){int h=g[a]<g[b]?head:((head&1)*2+(head>>1));if(make_tuple(min(g[a],g[b]),max(g[a],g[b]),h)<key)repr=false;}if(!repr)continue;
  for(int code=0;code<1000;code++){
   int c[5]={a,b,code%10,code/10%10,code/100},base=0,wild=0,over=0,inside=0;
   for(int i=0;i<5;i++){int q=rule(c[i],0);if(q>0)over|=1<<i;if(q<0)inside|=1<<i;
    for(int j=0;j<i;j++){int t=rule(c[i],c[j]);if(t>0)base|=bit(i,j);if(t<0)wild|=bit(i,j);}}
   int hi[8][2]={};
   for(int s=wild;;s=(s-1)&wild){int d[32];for(int i=0;i<32;i++){int g=(i<<10)|base|s;d[i]=F[g^1]-F[g];}
    for(int z=0;z<8;z++){int h=(z<<2)|head;hi[z][0]=max(hi[z][0],d[h]);hi[z][1]=max(hi[z][1],d[h]-d[over|(h&inside)]);}if(!s)break;}
   for(int z=0;z<8;z++)if(hi[z][0]||hi[z][1]){
    vector<int> row{a,b,head};row.resize(23);for(int i=0;i<3;i++){row[3+c[i+2]]++;row[13+c[i+2]]+=z>>i&1;}
    auto&v=table[row];for(int i=0;i<2;i++)v[i]+=hi[z][i];
   }
  }
 }
 for(auto&[k,v]:table){for(int h:k)out<<h<<' ';out<<v[0]<<' '<<v[1]<<'\n';}
}
