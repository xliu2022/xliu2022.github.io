// Count five-landmark witnesses for every root code (by automorphism on 27 labels).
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
int compact(Mask s,Mask mask){
#ifdef __BMI2__
    return _pext_u32(s,mask);
#else
    int res=0,i=0;while(mask){res+=!!(s&(mask&-mask))<<i++;mask&=mask-1;}return res;
#endif
}
struct Test{Mask mask,yes2,yes13;};
int main(int argc,char** argv){
    assert(argc==6); ifstream fi(argv[1]),classes(argv[2],ios::binary),orbits(argv[3]);
    int n;fi>>n;assert(n==27);array<string,27> B;for(auto &r:B)fi>>r;
    array<unsigned char,32768> lookup{};classes.read((char*)lookup.data(),lookup.size());assert(classes);
    vector<int> S{3,7,8,10,12,13,14,15,16,18,21,22,23,25,26};
    for(int size:{15,27}){
        if(size==27){S.clear();for(int j=0;j<27;j++)S.push_back(j);}
        vector<Test> tests;vector<Mask> codes{0,(1u<<size)-1};
        for(int j=0;j<27;j++){Mask z=0,own=0;for(int k=0;k<size;k++){z|=int(B[j][S[k]]=='1')<<k;own|=int(S[k]==j)<<k;}
            codes.push_back(z);codes.push_back(z|own);}
        for(int a=0;a<size;a++)for(int b=a+1;b<size;b++)for(int c=b+1;c<size;c++)for(int d=c+1;d<size;d++)for(int e=d+1;e<size;e++){
            array<int,5> ix{a,b,c,d,e};int base=0; Test t{};
            for(int j=0;j<5;j++){t.mask|=1u<<ix[j];for(int i=0;i<j;i++)base|=(B[S[ix[i]]][S[ix[j]]]=='1')<<(j*(j-1)/2+i);}
            for(int pat=0;pat<32;pat++){int k=lookup[base+(pat<<10)];if(k&1)t.yes2|=1u<<pat;if(k&2)t.yes13|=1u<<pat;}
            if(t.yes13)tests.push_back(t);
        }
        vector<Mask> words;
        if(size==15){for(Mask i=0;i<(1u<<15);i++)words.push_back(i);}
        else {string line;while(getline(orbits,line))words.push_back(stoul(line));assert(words.size()==5486);}
        vector<array<int64_t,6>> results(words.size());
        #pragma omp parallel for schedule(static)
        for(size_t i=0;i<words.size();i++){
            array<int,27> incidences{};auto s=words[i];int dist=size,stdDist=size,hit2=0,hit13=0;
            for(size_t j=0;j<codes.size();j++){int h=__builtin_popcount(s^codes[j]);dist=min(dist,h);if(j>=2)stdDist=min(stdDist,h);}
            for(auto t:tests){int pos=compact(s,t.mask);hit2+=(t.yes2>>pos)&1;int present=(t.yes13>>pos)&1;hit13+=present;
                if(present&&size==15)for(Mask m=t.mask;m;m&=m-1)incidences[__builtin_ctz(m)]++;}
            assert(bool(hit2)==bool(dist)&&bool(hit13)==bool(dist));
            int64_t sq=0;for(int v:incidences)sq+=int64_t(v)*v;results[i]={dist,stdDist,hit2,hit13,*max_element(incidences.begin(),incidences.end()),sq};
        }
        ofstream f(argv[size==15?4:5]);for(size_t i=0;i<words.size();i++){
            f<<words[i];for(auto v:results[i])f<<' '<<v;f<<'\n';}assert(f.good());
    }
}
