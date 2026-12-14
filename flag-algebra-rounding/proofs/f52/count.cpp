// Directly check the insertion and pair polynomials of the sixteen-part template.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <omp.h>

using Labels = std::array<int,6>;
using Counts = std::array<std::int64_t,6>;

void require(bool ok, const char *why) {
    if (!ok) throw std::runtime_error(why);
}

constexpr int bit(int i, int j) {
    if (i>j) std::swap(i,j);
    return 1 << (j*(j-1)/2+i);
}

bool edge(int i, int j) { return i/8==j/8 && i!=j; }

int template_mask(const Labels &c,int n) {
    int mask=0;
    for (int j=1; j<n; ++j)
        for (int i=0; i<j; ++i)
            if (edge(c[i],c[j])) mask|=bit(i,j);
    return mask;
}

std::array<bool,1<<15> target() {
    // Zhang's labelled copy: vertex 2 is isolated; edge 34 is missing.
    const std::array<std::array<int,2>,9> F{{
        {0,1},{0,3},{0,4},{0,5},{1,3},{1,4},{1,5},{3,5},{4,5}
    }};
    std::array<bool,1<<15> accept{};
    Labels p{0,1,2,3,4,5};
    do {
        int g=0;
        for (auto ij:F) g|=bit(p[ij[0]],p[ij[1]]);
        accept[g]=true;
    } while (std::next_permutation(p.begin(),p.end()));
    require(std::count(accept.begin(),accept.end(),true)==60,"target orbit");
    return accept;
}

int main() {
    const auto accept=target();
    constexpr int profiles=1<<16;
    std::vector<Counts> coeff(profiles);
    int convexity_failures=0;
    // Five ordinary vertices, followed by an arbitrary vertex with any of 32 adjacency codes.
    #pragma omp parallel reduction(+:convexity_failures)
    {
        std::vector<Counts> local(profiles);
        #pragma omp for schedule(static)
        for (int raw=0; raw<(1<<20); ++raw) {
            Labels c{};
            int k=0;
            for (int i=0;i<5;++i) {
                c[i]=(raw>>(4*i))&15;
                k+=c[i]<8;
            }
            int g=template_mask(c,5);
            for (int code=0;code<32;++code) {
                if (!accept[g|(code<<10)]) continue;
                int yes=0,no=0;
                for (int i=0;i<5;++i) {
                    if (code&(1<<i)) yes|=1<<c[i];
                    else no|=1<<c[i];
                }
                // A repeated class cannot be both joined to and missed by a successful root.
                if (yes&no) { ++convexity_failures; continue; }
                // On binary profiles expand the factors 1-q by inclusion-exclusion.
                for (int s=no;;s=(s-1)&no) {
                    local[yes|s][k]+=__builtin_parity(s) ? -1 : 1;
                    if (!s) break;
                }
            }
        }
        #pragma omp critical
        for (int code=0;code<profiles;++code)
            for (int k=0;k<=5;++k) coeff[code][k]+=local[code][k];
    }
    require(convexity_failures==0,"mixed adjacency to identical classes");
    for (int i=0;i<16;++i)
        for (int code=0;code<profiles;++code)
            if (code&(1<<i))
                for (int k=0;k<=5;++k) coeff[code][k]+=coeff[code^(1<<i)][k];
    auto root=[](int i) {return (6+4*(8-i))*i*(i-1)*(i-2);};
    auto iso=[](int i) {return 10*(8-i)*(7-i)*(6-i)*(5-i);};
    for (int code=0;code<profiles;++code) {
        int i=__builtin_popcount(code&255), j=__builtin_popcount(code>>8);
        Counts expected{iso(j),5*(8-i)*root(j),0,0,5*(8-j)*root(i),iso(i)};
        require(coeff[code]==expected,"insertion polynomial");
    }

    std::array<Counts,256> diff{};
    // The pair is forced to its prescribed value or its opposite, keeping the same other colours.
    #pragma omp parallel for schedule(static)
    for (int pair=0;pair<256;++pair) {
        Labels c{pair/16,pair%16,0,0,0,0};
        for (int raw=0;raw<(1<<16);++raw) {
            int k=0;
            for (int i=0;i<4;++i) {
                c[i+2]=(raw>>(4*i))&15;
                k+=c[i+2]<8;
            }
            int g=template_mask(c,6);
            diff[pair][k]+=int(accept[g])-int(accept[g^1]);
        }
    }
    for (int p=0;p<256;++p) {
        Counts expected{};
        int i=p/16,j=p%16;
        if (i/8!=j/8) expected[0]=expected[4]=2100;
        else expected[i<8?3:1]=4*8*(i==j?84:150);
        require(diff[p]==expected,"signed pair polynomial");
    }
    std::cout<<"F52 orbit size 60\n"
             <<"rooted labelled samples "<<(1<<25)<<"\n"
             <<"binary profiles "<<profiles<<"\n"
             <<"mixed profiles on repeated labels "<<convexity_failures<<"\n"
             <<"ordered pair types 256\n"
             <<"six-colour assignments "<<(1<<24)<<"\n"
             <<"All integer coefficient checks passed.\n";
}
