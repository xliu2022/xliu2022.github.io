// Second verifier. This evaluates the ordered indicators directly, including
// individual anchor colours. No orbit or product files of the first verifier.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <string>
using namespace std;
using Z=__int128_t;
using Vec=array<Z,4>;
using Adj=array<int,8>;
using Perm=array<int,8>;
struct Block {int n;vector<int> lab;vector<Vec> grams;};
array<vector<Block>,7> table;
int ti(int k){return k*(k-1)/2;}
void test(bool b){if(!b)throw runtime_error("bad input");}
void output(Z x){
 if(x<0){cout<<'-';x=-x;}
 if(x>9)output(x/10);
 cout<<char('0'+x%10);
}
Adj decode(string s,int n){
 Adj a{};test(s[0]==63+n);
 for(int j=1,p=0;j<n;++j)for(int i=0;i<j;++i,++p){
  if(((s[1+p/6]-63)>>(5-p%6))&1){a[j]|=1<<i;a[i]|=1<<j;}
 }
 return a;
}
void read_data(istream& in){
 for(int t:{0,2,4,6})table[t].resize(1<<ti(t));
 int count;in>>count;test(count==170);
 while(count--){
  int t,h,n;in>>t>>h>>n;
  test(t>=0&&t<=6&&t%2==0&&h>=0&&h<int(table[t].size())&&n>=1&&n<=272);
  auto& b=table[t][h];test(!b.n);b.n=n;
  b.lab.resize(1<<(ti((8+t)/2)-ti(t)));
  for(int& v:b.lab){in>>v;test(v<n&&v>=0);}
  b.grams.resize(n*n);
  for(int k=0;k<4;k++){
   int r;in>>r;test(r>=0&&r<=272);
   if(!r)continue;
   vector<int64_t> f(r*n);
   for(auto& x:f){in>>x;test(x>-(1LL<<45)&&x<(1LL<<45));}
   for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
    Z sum=0;for(int l=0;l<r;l++)sum+=Z(f[r*i+l])*f[r*j+l];
    b.grams[i*n+j][k]=b.grams[j*n+i][k]=sum;
   }
  }
 }
 test(bool(in));
}
struct Result {
 int least=1<<28,greatest=-1;
 array<int,8> seven;
 int target=0;
 Vec flag{};
 Z seed=0;
};
int main(int argc,char**argv){
 test(argc==4);ifstream input(argv[1]);read_data(input);
 vector<Perm> pp;
 Perm p{0,1,2,3,4,5,6,7};
 do{pp.push_back(p);}while(next_permutation(p.begin(),p.end()));
 for(int n:{7,8}){
  ifstream cat(argv[n-5]);vector<Adj> all;string g;
  while(cat>>g)all.push_back(decode(g,n));
  vector<Result> out(all.size());
  #pragma omp parallel for schedule(dynamic,4)
  for(int row=0;row<int(all.size());++row){
   auto& a=all[row];auto& res=out[row];res.seven.fill(1<<21);
   for(const auto& p:pp){
    if(n==7&&p[7]!=7)continue;
    int y[8]={},bits=0;
    for(int j=1;j<n;j++){
     for(int i=0;i<j;i++)y[j]|=((a[p[j]]>>p[i])&1)<<i;
     bits|=y[j]<<ti(j);
    }
    res.least=min(res.least,bits);res.greatest=max(res.greatest,bits);
    if(n==7)continue;
    res.seven[p[7]]=min(res.seven[p[7]],bits&((1<<21)-1));
    // 0 has two incident missing edges, 5 is isolated.
    res.target+=((bits&32767)==1020); // bits 0 and 1 missing, bits 10 through 14 absent
    if(__builtin_popcount(bits&7)==2){
     int d[8]={};for(int j=3;j<=7;j++)d[j]=!(y[j]&7);
     int q[8]={};for(int j=4;j<=7;j++)q[j]=!d[j]&&!(y[j]&8);
     Z left=(832-1000*d[6])*(832-1000*d[7]);
     Z tail=35LL*(1000*d[3]-168)*(1000*d[4]-168)-24000;
     if(!d[3]&&d[4]&&(y[4]&8))tail+=100000000;
     res.seed+=left*tail;
     if(!d[3]&&q[4]&&q[5])res.seed+=Z(1200000000LL)*(100*q[6]-16)*(100*q[7]-16);
    }
    for(int t:{0,2,4,6}){
     const auto& b=table[t][bits&((1<<ti(t))-1)];
     if(!b.n)continue;
     int r=(8-t)/2;
     int id=0;
     for(int l=0;l<2;l++){
      int code=0,pos=0;
      for(int j=0;j<r;j++){
       int line=y[t+l*r+j];
       code|=(line&((1<<t)-1))<<pos;pos+=t;
       code|=(line>>(t+l*r))<<pos;pos+=j;
      }
      id=b.n*id+b.lab[code];
     }
     for(int j=0;j<4;j++)res.flag[j]+=b.grams[id][j];
    }
   }
  }
  for(auto& r:out){
   cout<<r.least;
   if(n==8){
    cout<<" "<<((1<<28)-1-r.greatest)<<" "<<r.target<<" ";output(r.seed);
    for(auto x:r.seven)cout<<" "<<x;
    for(auto x:r.flag){cout<<" ";output(x);}
   }
   cout<<'\n';
  }
 }
}
