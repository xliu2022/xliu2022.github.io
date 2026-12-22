// Independent fixed-point check in z=(q-4/57)/(1/13-4/57) coordinates.
#include <algorithm>
#include <cassert>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using I=unsigned __int128;
using Seg=std::pair<I,I>;
using Set=std::vector<Seg>;
I read(std::string s){
  assert(!s.empty());I a=0;
  for(char c:s){
    assert('0'<=c&&c<='9');
    assert(a<(I(1)<<90));a=10*a+(c-'0');
  }
  assert(a<(I(1)<<90));return a;
}
int main(int argc,char**argv){
  assert(argc==2);
  std::ifstream f(argv[1]);std::string t;
  std::getline(f,t);
  Set S;I d=0;
  std::string a,b,x,y,w;
  while(f>>a>>b>>x>>y>>w){
    if(!d)d=read(w);
    assert(d>0&&read(w)==d);
    Seg z={read(x),read(y)};
    assert(z.first<z.second&&z.second<=d&&(S.empty()||S.back().second<z.first));
    auto verifyQ=[&](std::string s,I endpoint){
        auto k=s.find('/');
        assert(k!=std::string::npos);
        I u=read(s.substr(0,k)), v=read(s.substr(k+1));
        assert(v>0&&u<v&&v<(I(1)<<48)&&d<(I(1)<<62));
        assert(741*u>=52*v && (741*u-52*v)*d==5*v*endpoint);
    };
    verifyQ(a,z.first);verifyQ(b,z.second);
    S.push_back(z);
  }
  assert(f.eof()&&S.size()==714&&S.front().first==0&&S.back().second==d);
  Set cur={{0,0}},image;
  // S+S+... one set at a time. All intermediate integers < 2^110.
  for(int n=1;n<=7;n++){
    Set all;
    for(auto [a,b]:cur)for(auto [c,e]:S)all.emplace_back(a+c,b+e);
    std::sort(all.begin(),all.end());cur.clear();
    for(auto [a,b]:all){
       if(cur.empty()||a>cur.back().second)cur.emplace_back(a,b);
       else cur.back().second=std::max(cur.back().second,b);
    }
    if(n==3){
       assert(cur.size()==478);
       for(auto [a,b]:cur)image.emplace_back((78*d+a)*2401,(78*d+b)*2401);
    }
  }
  assert(cur.size()==236);
  for(auto [a,b]:cur)image.emplace_back(81*a,81*b);
  std::sort(image.begin(),image.end());
  for(auto& [a,b]:S){a*=194481;b*=194481;}
  assert(S==image);
  std::cout<<"PASS fixed set in z: 236 + 478 disjoint positive intervals\n";
}
