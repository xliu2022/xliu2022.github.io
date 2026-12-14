#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
using Word=unsigned;
constexpr array<int,10> labels{3,5,9,17,6,10,18,12,20,24};
int slot(int i,int j){return max(i,j)*(max(i,j)-1)/2+min(i,j);}
int bit(Word h,int i,int j){return h>>slot(i,j)&1;}
int P(int i,int j){return i==j?-1:!(labels[i]&labels[j]);}
Word parse(const string&s){Word v=0;for(int k=0;k<28;k++)v|=Word((s[1+k/6]-63)>>(5-k%6)&1)<<k;return v;}
struct Rule {array<int,64> cls;};
struct Mark {int k,au;string name;vector<vector<Rule>> rules;};
struct Cut{vector<int> roots,others;};
int main(int argc,char**v){
 if(argc!=4)return 2;ifstream info(v[1]),host(v[2]);string name;vector<Mark> marks;vector<Cut> cuts[7];
 for(int k:{5,6}) for(unsigned s=0;s<256;s++)if(__builtin_popcount(s)==k){Cut c;for(int i=0;i<8;i++)(s>>i&1?c.roots:c.others).push_back(i);cuts[k].push_back(c);}
 int k,au;
 while(info>>name>>k>>au){
  Mark m{k,au,name,{}};m.rules.resize(1<<(k*(k-1)/2));vector<int> S(k);for(int&i:S)info>>i;
  vector<int> p(k);iota(p.begin(),p.end(),0);
  do{Word h=0;for(int j=1;j<k;j++)for(int i=0;i<j;i++)h|=P(S[p[i]],S[p[j]])<<slot(i,j);
     Rule r{};for(int q=0;q<1<<k;q++){int best=k+1,cls=-1;for(int color=0;color<10;color++){
         int d=0;for(int t=0;t<k;t++){int val=P(color,S[p[t]]);if(val>=0&&val!=(q>>t&1))d++;}
         if(d<best){best=d;cls=color;}
       }r.cls[q]=cls;} m.rules[h].push_back(r);
  }while(next_permutation(p.begin(),p.end()));
  for(auto&r:m.rules)if(!r.empty()&&int(r.size())!=au)throw runtime_error("automorphism normalization");
  marks.push_back(move(m));
 }
 vector<string> names;while(host>>name)names.push_back(name);if(names.size()!=12346)throw runtime_error("host count");
 vector<vector<array<int,3>>> rows(names.size(),vector<array<int,3>>(marks.size()));
 #pragma omp parallel for schedule(dynamic,32)
 for(size_t l=0;l<names.size();l++){
  Word g=parse(names[l]);
  for(size_t t=0;t<marks.size();t++){
   const auto&m=marks[t];int k=m.k;auto&z=rows[l][t];
   for(auto&C:cuts[k]){
    Word h=0;for(int j=1;j<k;j++)for(int i=0;i<j;i++)h|=bit(g,C.roots[i],C.roots[j])<<slot(i,j);
    if(m.rules[h].empty())continue;
    int sig[3]{};for(size_t i=0;i<C.others.size();i++)for(int j=0;j<k;j++)sig[i]|=bit(g,C.others[i],C.roots[j])<<j;
    for(auto&r:m.rules[h])for(size_t i=1;i<C.others.size();i++)for(size_t j=0;j<i;j++){int x=r.cls[sig[i]],y=r.cls[sig[j]],a=P(x,y);
       z[0]++;z[1]+=a>=0&&bit(g,C.others[i],C.others[j])!=a;z[2]+=10*(x==y)-1;}
   }
  }
 }
 ofstream out(v[3]);for(size_t i=0;i<rows.size();i++){out<<names[i];for(auto& z:rows[i])for(auto x:z)out<<' '<<x;out<<'\n';}
}
