// Schoolbook integer Gram products and a completely separate host contraction.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <array>
#include <string>
using namespace std;
using Wide=__int128_t;
template<class T> T read(ifstream& f){
    T v;if(!f.read(reinterpret_cast<char*>(&v),sizeof(v)))throw runtime_error("unexpected end of binary table");return v;
}
string decimal(Wide a){
    if(!a)return "0";if(a<0)return "-"+decimal(-a);string s;
    while(a){s.push_back('0'+a%10);a/=10;}reverse(s.begin(),s.end());return s;
}
int main(int argc,char**argv){
    if(argc!=4)return 1;ifstream factors(argv[1],ios::binary),orders(argv[2],ios::binary);ofstream sums(argv[3]);vector<Wide> grams;
    if(read<uint32_t>(factors)!=170)return 1;
    for(int b=0;b<170;b++){
        uint32_t n=read<uint32_t>(factors),m=read<uint32_t>(factors);if(n>300||m>600)return 2;
        vector<int64_t>B(n*m);if(m&&!factors.read((char*)B.data(),B.size()*sizeof(int64_t)))return 3;
        for(unsigned i=0;i<n;i++)for(unsigned j=0;j<=i;j++){
            Wide inner=0;for(unsigned k=0;k<m;k++)inner+=Wide(B[i*m+k])*B[j*m+k];grams.push_back(inner);
        }
    }
    for(unsigned h=0;h<12346;h++){
        unsigned n=read<uint32_t>(orders);array<uint32_t,7> target;
        for(auto &d:target)d=read<uint32_t>(orders);
        Wide total=0;
        for(unsigned j=0;j<n;j++){auto i=read<uint32_t>(orders);unsigned count=read<uint32_t>(orders);total+=Wide(count)*grams.at(i);}
        sums<<target[0]<<' '<<decimal(total)<<'\n';
    }
    if(orders.peek()!=EOF||factors.peek()!=EOF||!sums)return 4;return 0;
}
