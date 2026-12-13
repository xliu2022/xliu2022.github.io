// Map a labelled n-vertex adjacency word to the index of its unlabelled graph.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

int pairs(int n){return n*(n-1)/2;}
int edge(int i,int j){return pairs(std::max(i,j))+std::min(i,j);}

int main(int argc,char** argv){
    if(argc!=5) return 1;
    int n=std::stoi(argv[1]);
    if(n<1 || n>8) return 1;
    int bits=pairs(n),chunks=(bits+6)/7,orders=1;
    for(int i=2;i<=n;++i)orders*=i;
    std::vector<unsigned> hosts;
    std::ifstream input(argv[2]);std::string word;
    while(input>>word){
        if(word.size()!=size_t(1+(bits+5)/6) || word[0]-63!=n) throw std::runtime_error("bad graph6");
        unsigned m=0;
        for(int i=0;i<bits;++i)if((word[1+i/6]-63)&(32>>(i%6)))m|=1U<<i;
        hosts.push_back(m);
    }
    std::vector<unsigned> actions(chunks*128*orders);
    std::array<int,8> labels{0,1,2,3,4,5,6,7};
    int order=0;
    do {
        std::array<unsigned,32> image{};
        for(int j=1;j<n;++j)for(int i=0;i<j;++i)image[edge(i,j)]=1U<<edge(labels[i],labels[j]);
        for(int part=0;part<chunks;++part)for(int u=1;u<128;++u)
            actions[(128*part+u)*orders+order]=actions[(128*part+(u&(u-1)))*orders+order]
                                               |image[7*part+__builtin_ctz(u)];
        ++order;
    }while(std::next_permutation(labels.begin(),labels.begin()+n));
    if(order!=orders)throw std::runtime_error("permutation count");
    std::vector<unsigned> minimum(hosts.size());
    std::vector<int> orbit(hosts.size());
    std::vector<uint16_t> lookup(size_t(1)<<bits,UINT16_MAX);
    auto visit=[&](int h,bool fill){
        unsigned m=hosts[h],least=m;int stabilizer=0;
        std::array<const unsigned*,4> table{};
        for(int c=0;c<chunks;++c)table[c]=&actions[(128*c+((m>>(7*c))&127))*orders];
        for(int k=0;k<orders;++k){
            unsigned next=0;
            for(int c=0;c<chunks;++c)next|=table[c][k];
            if(fill) lookup[next]=h;
            else{least=std::min(least,next);stabilizer+=next==m;}
        }
        if(!fill){minimum[h]=least;orbit[h]=orders/stabilizer;}
    };
    #pragma omp parallel for schedule(dynamic,8)
    for(size_t h=0;h<hosts.size();++h)visit(h,false);
    if(std::set<unsigned>(minimum.begin(),minimum.end()).size()!=hosts.size()
       ||std::accumulate(orbit.begin(),orbit.end(),uint64_t(0))!=lookup.size())
        throw std::runtime_error("incomplete or repeated orbits");
    #pragma omp parallel for schedule(dynamic,8)
    for(size_t h=0;h<hosts.size();++h)visit(h,true);
    std::ofstream out(argv[3],std::ios::binary);out.write(reinterpret_cast<const char*>(lookup.data()),2*lookup.size());
    std::ofstream sizes(argv[4]);for(int x:orbit)sizes<<x<<'\n';
    if(!out||!sizes)throw std::runtime_error("catalogue output");
    std::cout<<n<<" "<<hosts.size()<<" "<<lookup.size()<<"\n";
}
