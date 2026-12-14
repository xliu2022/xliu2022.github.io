#pragma once
// Score every ten-vertex graph by its nine-deletions and count both targets directly.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif

using Word=uint64_t;
using Int=__int128_t;
using Clock=std::chrono::steady_clock;
#include "require.hpp"
int pos(int i,int j){int h=std::max(i,j);return h*(h-1)/2+std::min(i,j);}
Word decode(const std::string& s,int n){
    int edges=n*(n-1)/2;require(s.size()==size_t(1+(edges+5)/6) && s[0]==char(63+n),"graph6");
    Word m=0;for(int j=0;j<edges;++j)m|=Word(((s[1+j/6]-63)>>(5-j%6))&1)<<j;
    return m;
}
Word positions(int n,int subset){
    Word out=0;
    for(int j=1;j<n;++j)for(int i=0;i<j;++i)
        if((subset>>i&1)&&(subset>>j&1))out|=Word(1)<<pos(i,j);
    return out;
}
Word extract(Word m,Word mask){
#ifdef __BMI2__
    return _pext_u64(m,mask);
#else
    Word r=0,v=1;
    for(;mask;mask&=mask-1,v<<=1)if(m&(mask&-mask))r|=v;
    return r;
#endif
}
Int integer(const std::string& s){
    Int x=0;size_t i=(s[0]=='-');
    for(;i<s.size();++i){require(s[i]>='0'&&s[i]<='9',"integer score");x=10*x+(s[i]-'0');}
    return s[0]=='-'?-x:x;
}
std::string decimal(Int x){
    if(x==0)return "0";
    bool neg=x<0;if(neg)x=-x;std::string s;
    while(x){s.push_back(char('0'+x%10));x/=10;}
    if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;
}
Word mix(Word x){
    x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
}
struct Index{
    static constexpr size_t size=1<<20;
    std::vector<Word> keys=std::vector<Word>(size);
    std::vector<int> ids=std::vector<int>(size,-1);
    size_t slot(Word key)const{
        size_t i=mix(key)&(size-1);
        while(ids[i]>=0 && keys[i]!=key)i=(i+1)&(size-1);
        return i;
    }
    void add(Word key,int id){
        size_t i=slot(key);require(ids[i]==-1,"non-injective nine-point key");keys[i]=key;ids[i]=id;
    }
    int get(Word key)const{
        int id=ids[slot(key)];require(id>=0,"missing nine-point isomorphism class");return id;
    }
};
