// Count pairs of rooted five-vertex flags for all graphs on nine vertices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __BMI2__
#include <immintrin.h>
#endif

using Word=uint64_t;
int position(int i,int j){return std::max(i,j)*(std::max(i,j)-1)/2+std::min(i,j);}
int pop(unsigned v){return __builtin_popcount(v);}
unsigned extract(Word word,Word mask){
#ifdef __BMI2__
    return unsigned(_pext_u64(word,mask));
#else
    unsigned res=0,step=1;
    for(;mask;mask&=mask-1,step<<=1)if(word&(mask&-mask))res|=step;
    return res;
#endif
}
struct Split {int left,right,a,b;};
int main(int argc,char** argv){
    if(argc!=3)return 1;
    std::array<int,1024> flag;flag.fill(-1);int classes=0;
    for(unsigned g=0;g<1024;++g)if(flag[g]<0){
        std::array<int,5>p{0,1,2,3,4};
        do{
            int renamed=0;
            for(int j=1;j<5;++j)for(int i=0;i<j;++i)if(g&(1U<<position(i,j)))renamed|=1U<<position(p[i],p[j]);
            flag[renamed]=classes;
        }while(std::next_permutation(p.begin()+1,p.end()));
        ++classes;
    }
    if(classes!=90)throw std::runtime_error("rooted class count");
    std::array<std::array<uint16_t,1024>,5> lookup{};
    for(int root=0;root<5;++root){
        std::array<int,5> order{};order[0]=root;int k=1;
        for(int v=0;v<5;++v)if(v!=root)order[k++]=v;
        for(unsigned g=0;g<1024;++g){
            int m=0;for(int j=1;j<5;++j)for(int i=0;i<j;++i)
                if(g&(1U<<position(order[i],order[j])))m|=1U<<position(i,j);
            lookup[root][g]=flag[m];
        }
    }
    std::array<Word,126> edges{};std::array<int,512> id{};int used=0;
    for(unsigned s=0;s<512;++s)if(pop(s)==5){
        id[s]=used;
        for(int j=1;j<9;++j)for(int i=0;i<j;++i)
            if((s>>i&1)&&(s>>j&1))edges[used]|=Word(1)<<position(i,j);
        ++used;
    }
    std::vector<Split> splits;
    for(int r=0;r<9;++r)for(unsigned a=0;a<512;++a)if(pop(a)==5&&(a>>r&1)){
        unsigned b=(511^a)|(1U<<r);if(b<a)continue;
        splits.push_back({id[a],id[b],pop(a&((1U<<r)-1)),pop(b&((1U<<r)-1))});
    }
    if(splits.size()!=315)throw std::runtime_error("incorrect split count");
    std::vector<Word> hosts;std::ifstream input(argv[1]);std::string name;
    while(input>>name){
        if(name.size()!=7 || name[0]!='H')throw std::runtime_error("invalid nine-vertex graph6");
        Word m=0;for(int i=0;i<36;++i)if((name[1+i/6]-63)&(32>>(i%6)))m|=Word(1)<<i;
        hosts.push_back(m);
    }
    if(hosts.size()!=274668)throw std::runtime_error("incomplete gallery");
    std::vector<std::vector<uint16_t>> rows(hosts.size());
    #pragma omp parallel
    {
        std::array<uint16_t,4095> freq{};std::array<int,315> touched{};std::array<unsigned,126> codes{};
        #pragma omp for schedule(static)
        for(size_t h=0;h<hosts.size();++h){
            for(size_t g=0;g<edges.size();++g)codes[g]=extract(hosts[h],edges[g]);
            int n=0;
            for(const auto& s:splits){
                int a=lookup[s.a][codes[s.left]],b=lookup[s.b][codes[s.right]];
                if(a<b)std::swap(a,b);
                int col=a*(a+1)/2+b;if(!freq[col]++)touched[n++]=col;
            }
            auto& row=rows[h];row.reserve(1+2*n);row.push_back(n);
            for(int i=0;i<n;++i){int col=touched[i];row.push_back(col);row.push_back(freq[col]);freq[col]=0;}
        }
    }
    std::ofstream out(argv[2],std::ios::binary);
    for(const auto& row:rows)out.write(reinterpret_cast<const char*>(row.data()),row.size()*2);
    if(!out)throw std::runtime_error("output failed");
}
