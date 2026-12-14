// Tabulate the maximum old dual coefficient for each six-point detector count.
// The 8/9/10-point lift has exactly the denominator from upper45.py.
#include "deck.hpp"
#include <omp.h>
#include <filesystem>
struct Record { uint64_t low,high; unsigned char types[13],pad[3]; }; static_assert(sizeof(Record)==32);
using namespace std;
struct Peak { bool used=false; Int high=0; string graph; void add(Int v,const string& s){if(!used||v>high){used=true;high=v;graph=s;}}};
int main(int argc,char** argv){
    const char* outpath=getenv("F45_SLACK_ROWS"); const char* bound=getenv("F45_BOUND_NUMERATOR"); require(!outpath||bound,"bound required for LP"); Int U=bound?integer(bound):0;
    require(argc>=7,"map8, nine scores, integer Gram config, types6, hosts8, ten-host chunks");
    ifstream map(argv[1],ios::binary),nine(argv[2]),cfg(argv[3]),small(argv[4],ios::binary),h8(argv[5]);
    vector<uint16_t> lookup(1<<28);map.read((char*)lookup.data(),lookup.size()*2);require(bool(map),"map8");
    array<unsigned char,32768> six;small.read((char*)six.data(),six.size());require(bool(small),"types6");
    array<Word,9> d9;for(int i=0;i<9;i++)d9[i]=positions(9,511^(1<<i));
    array<Word,12346> label;for(int i=0;i<12346;i++)label[i]=mix(i+197);
    Index ids;vector<Int> score;string h,x,y;int z;
    while(nine>>h>>x>>y>>z){Word g=decode(h,9),key=0;for(auto p:d9)key+=label[lookup[extract(g,p)]];ids.add(key,score.size());score.push_back(integer(x));}
    require(score.size()==274668,"nine coverage");
    vector<Word> sixcards;for(int s=0;s<256;s++)if(__builtin_popcount(s)==6)sixcards.push_back(positions(8,s));
    vector<array<int,13>> det_by_type; vector<int> det8,tar8;while(h8>>h){Word g=decode(h,8);int a=0,b=0;array<int,13> local{};for(auto c:sixcards){int t=six[extract(g,c)];a+=(t>1);b+=(t==1);if(t>1)++local[t-2];}det8.push_back(a);tar8.push_back(b);det_by_type.push_back(local);}
    require(det8.size()==12346,"eight coverage");
    array<int64_t,595> gram;array<int64_t,12346> correction;for(auto &q:gram)cfg>>q;for(auto &q:correction)cfg>>q;require(bool(cfg),"config");
    array<Word,45> cuts;int k=0;for(int j=1;j<10;j++)for(int i=0;i<j;i++)cuts[k++]=positions(10,1023^(1<<i)^(1<<j));
    array<array<Word,2>,126> split;k=0;for(int m=1;m<1024;m+=2)if(__builtin_popcount(m)==5)split[k++]={positions(10,m),positions(10,1023^m)};
    int five[1024],id=0;fill(five,five+1024,-1);
    for(int g=0;g<1024;g++)if(five[g]<0){array<int,5> p{0,1,2,3,4};do{int m=0;for(int j=1;j<5;j++)for(int i=0;i<j;i++)if(g>>pos(i,j)&1)m|=1<<pos(p[i],p[j]);five[m]=id;}while(next_permutation(p.begin(),p.end()));id++;}
    require(id==34,"five coverage");
    const char* liftfile=getenv("F45_DYADIC_ROWS");vector<vector<int64_t>> lifts;vector<vector<Peak>> lifted;
    if(liftfile){ifstream f(liftfile);int num;f>>num;require(num>0&&num<=10,"number of lifts");lifts.resize(num,vector<int64_t>(12346));for(auto& l:lifts)for(auto &v:l){f>>v;require(v>-(1LL<<48)&&v<(1LL<<48),"lift size");}require(bool(f),"lift rows");lifted.resize(argc-6,vector<Peak>(num));}
    vector<array<Peak,211>> peaks(argc-6),blow(argc-6);vector<int> num(argc-6);
    #pragma omp parallel for schedule(dynamic,1)
    for(int t=6;t<argc;t++){
        ifstream in(argv[t]);string host;ofstream details;if(outpath) details.open(filesystem::path(outpath)/(filesystem::path(argv[t]).filename().string()+".det"),ios::binary);
        while(in>>host){
            Word g=decode(host,10);array<Word,10> hashes{};Int corr=0;int k=0,a=0,b=0;array<int,13> kinds{};array<int64_t,10> add{};
            for(int j=1;j<10;j++)for(int i=0;i<j;i++){int h=lookup[extract(g,cuts[k++])];Word v=label[h];hashes[i]+=v;hashes[j]+=v;corr+=correction[h];a+=det8[h];b+=tar8[h];for(size_t u=0;u<lifts.size();u++)add[u]+=lifts[u][h];if(outpath)for(int j=0;j<13;j++)kinds[j]+=det_by_type[h][j];}
            require(a%6==0&&b%6==0,"six deck normalization");a/=6;b/=6;
            Int sum=0;for(auto v:hashes)sum+=score[ids.get(v)];
            int64_t sq=0;for(auto p:split){int u=five[extract(g,p[0])],v=five[extract(g,p[1])];if(u>v)swap(u,v);sq+=gram[v*(v+1)/2+u];}
            Int value=630*sum+5*(Int(1)<<64)*sq+14*(Int(1)<<50)*corr;
            for(size_t u=0;u<lifts.size();u++)lifted[t-6][u].add(value+Int(add[u])*630*2*40320*(Int(1)<<44),host);
            if(outpath){Int g=U-value;require(g>=0,"negative slack"); Record r{};r.low=uint64_t(g);r.high=uint64_t(g>>64); for(int j=0;j<13;j++){require(kinds[j]%6==0,"detector normalization");r.types[j]=kinds[j]/6;}details.write((char*)&r,sizeof(r));} peaks[t-6][a].add(value,host);blow[t-6][a].add(b,host);++num[t-6];
        }require(in.eof()&&num[t-6]&&(!outpath||details.good()),"chunk");
    }
    if(liftfile){const char* result=getenv("F45_LIFT_RESULT");require(result,"lift result path");ofstream report(result);for(size_t u=0;u<lifts.size();u++){Peak p;for(auto &chunk:lifted)p.add(chunk[u].high,chunk[u].graph);report<<decimal(p.high)<<' '<<p.graph<<'\n';}require(report.good(),"write lift result");}
    int count=0;for(auto n:num)count+=n;require(count==12005168,"full census");cout<<"hosts "<<count<<'\n';
    for(int a=0;a<=210;a++){Peak p,r;for(int t=0;t<argc-6;t++)if(peaks[t][a].used){p.add(peaks[t][a].high,peaks[t][a].graph);r.add(blow[t][a].high,blow[t][a].graph);}if(p.used)cout<<a<<' '<<decimal(p.high)<<' '<<p.graph<<' '<<decimal(r.high)<<' '<<r.graph<<'\n';}
}
