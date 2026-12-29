#pragma once
// Graph6 reader and bit operations shared by the root and nine-vertex checks.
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
