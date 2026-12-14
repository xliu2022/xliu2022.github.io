// Labelled-root expectation with distinct witnesses and probe vertices.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Order=array<int,8>;
int pairpos(int i,int j){if(i>j)swap(i,j);return j*(j-1)/2+i;}
int adj(int i,int j){return i<5&&j<5&&((i-j+5)%5==1||(j-i+5)%5==1);}
int main(int argc,char**argv){
 if(argc!=4)return 1;int m=atoi(argv[1]),k=atoi(argv[2]);if(m<5||m>6||k<4||k>m)return 1;
 int type[64],good[64];
 for(int s=0;s<(1<<k);s++){
  int best=20,exact=0;good[s]=0;
  for(int i=0;i<m;i++){int mistakes=0;for(int j=0;j<k;j++)if(j!=i)mistakes+=((s>>j)&1)!=adj(i,j);
    if(!mistakes){exact++;good[s]|=i<5;}
    if(mistakes<best){type[s]=i;best=mistakes;}
  }if(exact>1)throw runtime_error("ambiguous clean type");
 }
 struct Root{unsigned yes,no;Order p,tail;};vector<Root> roots;
 Order p{};iota(p.begin(),p.end(),0);do{
  if(!is_sorted(p.begin()+k,p.end()))continue;Root r{};r.p=p;
  for(int j=1;j<k;j++)for(int i=0;i<j;i++)(adj(i,j)?r.yes:r.no)|=1u<<pairpos(p[i],p[j]);
  roots.push_back(r);
 }while(next_permutation(p.begin(),p.end()));
 ifstream in(argv[3]);string code;while(in>>code){unsigned g=0;for(int j=0;j<28;j++)if((code[1+j/6]-63)&(32>>(j%6)))g|=1u<<j;
  long long row[3][3]={};
  for(const auto &r:roots)if((g&r.yes)==r.yes&&!(g&r.no)){
   int cls[8]={},ok[8]={};for(int i=k;i<8;i++){int s=0;for(int j=0;j<k;j++)s|=((g>>pairpos(r.p[i],r.p[j]))&1)<<j;cls[i]=type[s];ok[i]=good[s];}
   for(int i=k;i<8;i++)for(int j=i+1;j<8;j++){
    int h=0,l=0;for(int t=k;t<8;t++)if(t!=i&&t!=j){h+=ok[t];l++;}
    // Average the number of accepted single witnesses; multiplying by 2 avoids fractions.
    int weights[3]={2,l?2*h/l:0,l==2?int(h==2)*2:0};
    int bad=cls[i]!=cls[j]&&int((g>>pairpos(r.p[i],r.p[j]))&1)!=adj(cls[i],cls[j]);
    for(int z=0;z<3;z++){row[z][0]+=weights[z];row[z][1]+=weights[z]*bad;row[z][2]+=weights[z]*(m*int(cls[i]==cls[j])-1);}
   }
  }
  cout<<code;for(auto &col:row)for(auto v:col)cout<<' '<<v;cout<<'\n';
 }
}
