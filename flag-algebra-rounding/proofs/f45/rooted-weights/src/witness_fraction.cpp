// For each 27-bit probe orbit count all detector witnesses supported on each pair of template positions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif
using namespace std;
using Mask=uint32_t;
int pos(int i,int j){return j*(j-1)/2+i;}
int compress(Mask a,Mask mask){
#ifdef __BMI2__
    return _pext_u32(a,mask);
#else
    int r=0,i=0;while(mask){r|=!!(a&(mask&-mask))<<i++;mask&=mask-1;}return r;
#endif
}
struct Card{Mask mask,allow;array<unsigned short,10> pair;};
int main(int argc,char**argv){
    assert(argc==5);ifstream b(argv[1]),f(argv[2],ios::binary),orbs(argv[3]);int n;b>>n;assert(n==27);
    array<string,27> B;for(auto&s:B)b>>s;array<unsigned char,32768> lookup{};f.read((char*)lookup.data(),32768);assert(f);
    vector<Card> cards;array<Mask,27> rows{};for(int i=0;i<27;i++)for(int j=0;j<27;j++)rows[i]|=unsigned(B[i][j]=='1')<<j;
    for(int a=0;a<27;a++)for(int b=a+1;b<27;b++)for(int c=b+1;c<27;c++)
    for(int d=c+1;d<27;d++)for(int e=d+1;e<27;e++){
        array<int,5> x{a,b,c,d,e};int m=0;Card s{};
        for(int j=0;j<5;j++){s.mask|=1u<<x[j];for(int i=0;i<j;i++){m|=(B[x[i]][x[j]]=='1')<<pos(i,j);s.pair[pos(i,j)]=pos(x[i],x[j]);}}
        for(int v=0;v<32;v++)if(lookup[m+(v<<10)]&2)s.allow|=1u<<v;
        if(s.allow)cards.push_back(s);
    }
    vector<Mask> codes;string line;while(getline(orbs,line))codes.push_back(stoul(line));assert(codes.size()==5486);
    vector<array<int,4>> data(codes.size());
    #pragma omp parallel for schedule(dynamic,16)
    for(unsigned o=0;o<codes.size();o++){
        auto s=codes[o];array<int,351> count{};int total=0,d=min(__builtin_popcount(s),27-__builtin_popcount(s));
        for(int j=0;j<27;j++)d=min(d,__builtin_popcount((s^rows[j])&~(1u<<j)));
        for(const auto& c:cards)if((c.allow>>compress(s,c.mask))&1){total++;for(int j:c.pair)count[j]++;}
        auto it=max_element(count.begin(),count.end());assert(bool(total)==bool(d));
        data[o]={d,total,*it,int(it-count.begin())};
    }
    ofstream out(argv[4]);for(unsigned o=0;o<codes.size();o++){out<<codes[o];for(auto t:data[o])out<<' '<<t;out<<'\n';}
    assert(out.good());
}
