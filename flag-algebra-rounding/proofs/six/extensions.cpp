// Check all nine-vertex extensions whose eight-vertex cards have zero slack.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int pos(int i,int j) { return j*(j-1)/2+i; } // i < j
struct Pattern {
    int m=0, a[10][10]{};
    std::array<int,8> colors{};
    std::array<bool,256> possible{};

    void extensions(unsigned graph,int vertex) {
        if (vertex==8) {
            for (int c=0;c<m;++c) {
                int neighbors=0;
                for (int i=0;i<8;++i) neighbors|=a[c][colors[i]]<<i;
                possible[neighbors]=true;
            }
            return;
        }
        for (int c=0;c<m;++c) {
            int i=0;
            while (i<vertex && unsigned(a[c][colors[i]])==((graph>>pos(i,vertex))&1U)) ++i;
            if (i<vertex) continue;
            colors[vertex]=c;
            extensions(graph,vertex+1);
        }
    }
};

int main(int argc,char** argv) {
    if (argc!=4) return 1;
    std::ifstream spec(argv[1]),gallery(argv[2]),mapping(argv[3],std::ios::binary);
    Pattern B;
    if (!(spec>>B.m) || B.m<1 || B.m>10) return 2;
    for (int i=0;i<B.m;++i) for (int j=0;j<B.m;++j)
        if (!(spec>>B.a[i][j])|| (B.a[i][j]!=0 && B.a[i][j]!=1)) return 2;
    int h;
    std::vector<bool> tight(12346);
    while (spec>>h) { if(h<0 || h>=12346 || tight[h]) return 3; tight[h]=true; }
    std::vector<uint16_t> lookup(1U<<28);
    if (!mapping.read(reinterpret_cast<char*>(lookup.data()),2*lookup.size())) return 4;
    int hosts=0;
    uint64_t tested=0, admitted=0;
    std::string s;
    while (gallery>>s) {
        if (s.size()!=6||s[0]!='G'||hosts>=12346) return 5;
        unsigned g=0;
        for(int i=0;i<28;++i) if ((s[1+i/6]-63)&(32>>(i%6))) g|=1U<<i;
        if (lookup[g]!=hosts) return 6;
        if (!tight[hosts++]) continue;
        B.possible.fill(false);
        B.extensions(g,0);
        std::array<unsigned,8> base{};
        for(int v=0;v<8;++v) for (int j=1;j<8;++j) for(int i=0;i<j;++i)
            if (v!=i && v!=j && (g&(1U<<pos(i,j))))
                base[v]|=1U<<pos(i-(i>v),j-(j>v));
        for(unsigned n=0;n<256;++n) {
            ++tested;
            bool all=true;
            for (int v=0;v<8;++v) {
                unsigned low=(1U<<v)-1;
                unsigned tail=(n&low)|((n>>1)&~low);
                if (!tight[lookup[base[v]|(tail<<21)]]) {all=false;break;}
            }
            if (all!=B.possible[n]) {
                std::cerr<<"Mismatch at host "<<hosts-1<<" neighbors "<<n<<" all cards "<<all<<" admits coloring "<<B.possible[n]<<"\n";
                return 7;
            }
            admitted+=all;
        }
    }
    if(hosts!=12346) return 8;
    std::cout<<tested<<' '<<admitted<<'\n';
}
