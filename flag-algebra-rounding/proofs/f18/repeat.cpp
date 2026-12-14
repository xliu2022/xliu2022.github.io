// Second checker. Host partitions and algebraic arithmetic are independent of the Python implementation.
#include <algorithm>
#include <array>
#include <gmpxx.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using Big = mpz_class;
Big wide(__int128 x) {
    // Dot products have absolute value below 2^123.
    unsigned __int128 u=x<0 ? -x : x;
    Big result;
    mpz_import(result.get_mpz_t(),1,1,sizeof(u),0,0,&u);
    if(x<0)result=-result;
    return result;
}
using Order = std::array<int, 8>;
using Adj = std::array<std::array<int, 8>, 8>;
constexpr int factorial8 = 40320;
constexpr int pairs(int n) { return n * (n - 1) / 2; }
int edge(int i, int j) { return pairs(std::max(i,j)) + std::min(i,j); }

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
template <class T> T number(std::istream& file) {
    T value{};
    require(bool(file >> value), "short or invalid input");
    return value;
}
template <> Big number<Big>(std::istream& file) {
    std::string value;
    require(bool(file >> value), "invalid integer");
    return Big(value,10);
}

struct Quad {
    Big a=0,b=0;
    Quad& operator+=(const Quad& r) {a+=r.a;b+=r.b;return *this;}
    Quad operator*(int x) const {return {a*x,b*x};}
    Quad operator*(const Big& x) const {return {a*x,b*x};}
    Quad operator-(const Quad& r) const {return {a-r.a,b-r.b};}
    bool positive() const {
        if(b==0)return a>0;
        if(a==0)return b>0;
        if(a>0)return b>0 || a*a>10*b*b;
        return b>0 && a*a<10*b*b;
    }
};
Quad readquad(std::istream& f) {return {number<Big>(f),number<Big>(f)};}
struct Block {
    int t, n;
    std::vector<int> flag;
    std::vector<Quad> weighted_gram;
};
struct Data {
    std::vector<Block> blocks;
    std::array<std::vector<int>,7> index;
    Big unit;
    int scale;
    std::vector<Quad> extras;
    std::array<std::vector<std::tuple<int,uint32_t,int>>,1088> selections;

};

Data read_data(const char* path,bool six) {
    std::ifstream input(path);
    Data data;
    int block_count = number<int>(input), bits = number<int>(input);
    int basis_den = number<int>(input);
    Big correction_den = number<Big>(input);
    require(block_count == 169 && bits > 0 && bits <= 55 && basis_den > 0 && correction_den > 0,
            "invalid scaling");
    data.scale=basis_den;
    data.unit = (Big(1) << (2*bits)) * basis_den * basis_den * correction_den;
    for (int t : {0,2,4,6}) data.index[t].assign(1 << pairs(t), -1);
    for (int b = 0; b < block_count; ++b) {
        int t = number<int>(input), root = number<int>(input);
        int n = number<int>(input), d = number<int>(input);
        Big reserve_units = number<Big>(input);
        require((t==0 || t==2 || t==4 || t==6) && n>0 && n<=272 && d>0 && d<=n &&
                reserve_units>0, "invalid block dimensions");
        require(root>=0 && root<int(data.index[t].size()) && data.index[t][root]<0,
                "invalid ordered root");
        data.index[t][root] = b;
        int q = (8-t)/2;
        int num_codes = 1 << (pairs(t+q)-pairs(t));
        Block block{t,n,std::vector<int>(num_codes),std::vector<Quad>(n*n)};
        for (int& v : block.flag) {
            v = number<int>(input);
            require(v>=0 && v<n, "invalid flag index");
        }
        // The host recount groups together orders inside each tail.
        // Confirm that permuting the tail preserves its supplied flag index.
        Order tail{0,1,2,3,4,5,6,7};
        do {
            for (int raw=0; raw<num_codes; ++raw) {
                int permuted=0;
                for (int j=t; j<t+q; ++j)
                    for (int i=0; i<j; ++i)
                        permuted |= ((raw >> (edge(tail[i],tail[j])-pairs(t))) & 1)
                                    << (pairs(j)-pairs(t)+i);
                require(block.flag[raw]==block.flag[permuted], "flag depends on tail order");
            }
        } while (std::next_permutation(tail.begin()+t,tail.begin()+t+q));

        std::vector<std::vector<std::pair<int,int>>> E(n), F(n);
        for (int i=0; i<n; ++i) for (int j=0; j<d; ++j) {
            int value = number<int>(input);
            if (value) E[i].emplace_back(j,value);
        }
        for (int i=0; i<n; ++i) for (int j=0; j<d; ++j) {
            int value=number<int>(input);
            if(value) F[i].emplace_back(j,value);
        }
        std::vector<int64_t> L(d*d);
        for (auto& v : L) {
            v = number<int64_t>(input);
            require(v>=-(int64_t(1)<<57) && v<=(int64_t(1)<<57), "factor exceeds dot product bound");
        }
        int nc = number<int>(input);
        require(nc>=0 && nc<=d*(d+1)/2, "invalid number of corrections");
        std::set<std::pair<int,int>> seen;
        std::vector<Quad> H(d*d);
        for (int v=0; v<nc; ++v) {
            int i=number<int>(input), j=number<int>(input);
            Quad x=readquad(input);
            require(i>=0 && i<=j && j<d && seen.emplace(i,j).second, "invalid correction");
            H[i*d+j]=H[j*d+i]=x;
        }
        Big reserve = correction_den * reserve_units;
        for (int i=0; i<d; ++i) {
            H[i*d+i].a += reserve;
            Quad r=H[i*d+i];
            for (int j=0;j<d;++j) if(i!=j) {
                Quad v=H[i*d+j]; if(v.positive()) r=r-v;else r+=v;
            }
            require(r.positive(),"exhausted diagonal reserve");
        }
        // The reserve plus corrections is positive definite by strict diagonal dominance.
        // Adding correction_den * L L^T and applying E preserves semidefiniteness.
        for (int i=0; i<d; ++i) for (int j=0; j<=i; ++j) {
            __int128 dot=0; // absolute sum <= 272 * 2^114 < 2^123.
            for (int a=0; a<d; ++a) dot += __int128(L[i*d+a])*L[j*d+a];
            H[i*d+j].a += correction_den*wide(dot);
            H[j*d+i] = H[i*d+j];
        }
        std::vector<Quad> product(n*d);
        for (int i=0; i<n; ++i) for (auto [k,w] : E[i])
            for (int j=0; j<d; ++j) product[i*d+j] += H[k*d+j]*w;
        for(int i=0;i<n;i++)for(auto [k,w]:F[i])for(int j=0;j<d;j++) {
            Quad z=H[k*d+j]*w; product[i*d+j]+=Quad{10*z.b,z.a};
        }
        int qfac = 1;
        for (int j=2; j<=q; ++j) qfac*=j;
        for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
            Quad value;
            for (auto [k,w] : E[j]) value += product[i*d+k]*w;
            for(auto [k,w] : F[j]) {
                Quad z=product[i*d+k]*w;value+=Quad{10*z.b,z.a};
            }
            block.weighted_gram[i*n+j] = block.weighted_gram[j*n+i] = value*(qfac*qfac);
        }
        data.blocks.push_back(std::move(block));
    }
    int m=number<int>(input);require(m>0&&m<=5000,"unexpected local test size");
    for(int i=0;i<m;i++){
        Quad v=readquad(input);
        require(v.positive()||(v.a==0&&v.b==0),"negative multiplier");
        data.extras.push_back(v);
    }
    for(int i=0;i<m;i++){
        int n=number<int>(input),g=number<int>(input);
        uint32_t mask=number<uint32_t>(input);
        int r=number<int>(input);
        require((n==4||n==5)&&g>=0&&g<(1<<pairs(n))&&r>=1&&r<=5,"invalid predicate");
        data.selections[(n==4?0:64)+g].emplace_back(i,mask,r);
    }
    std::string extra;
    require(!(input >> extra), "extra data after certificate");
    return data;
}

struct Host { std::string g6; uint32_t mask; };
std::vector<Host> read_hosts(const char* path) {
    std::ifstream input(path);
    std::vector<Host> hosts;
    std::string g;
    while (input >> g) {
        require(g.size()==6 && g.front()=='G', "invalid eight-vertex graph6");
        for (auto c : g) require(c>=63 && c<=126, "invalid graph6 byte");
        require(((g[5]-63)&3)==0, "invalid graph6 padding");
        uint32_t mask=0;
        for (int k=0; k<28; ++k) mask |= uint32_t((g[1+k/6]-63)>>(5-k%6)&1)<<k;
        hosts.push_back({g,mask});
    }
    require(hosts.size()==12346, "wrong number of eight-vertex hosts");
    return hosts;
}

// Compute the least mask in each permutation orbit and its stabilizer size.
// Distinct minima and a total of 2^28 labelled masks establish completeness.
void verify_catalogue(const std::vector<Host>& hosts) {
    constexpr int chunks=4, words=128;
    std::vector<uint32_t> table(chunks*words*factorial8);
    Order p{0,1,2,3,4,5,6,7};
    int permutation=0;
    do {
        std::array<uint32_t,28> bits{};
        for (int j=1; j<8; ++j) for (int i=0; i<j; ++i)
            bits[pairs(j)+i] = 1U << edge(p[i],p[j]);
        for (int c=0; c<chunks; ++c) for (int a=1; a<words; ++a)
            table[(c*words+a)*factorial8+permutation] =
                table[(c*words+(a&(a-1)))*factorial8+permutation] | bits[7*c+__builtin_ctz(a)];
        ++permutation;
    } while (std::next_permutation(p.begin(),p.end()));
    std::vector<uint32_t> minima(hosts.size());
    std::vector<int> stabilizers(hosts.size());
    #pragma omp parallel for schedule(static)
    for (int h=0; h<int(hosts.size()); ++h) {
        uint32_t m=hosts[h].mask, best=m;
        const uint32_t* part[chunks];
        for (int c=0; c<chunks; ++c) part[c] = &table[(c*words+((m>>(7*c))&127))*factorial8];
        int aut=0;
        for (int i=0; i<factorial8; ++i) {
            uint32_t image=part[0][i]|part[1][i]|part[2][i]|part[3][i];
            best=std::min(best,image);
            aut+=image==m;
        }
        minima[h]=best; stabilizers[h]=aut;
    }
    std::sort(minima.begin(),minima.end());
    require(std::adjacent_find(minima.begin(),minima.end())==minima.end(), "duplicate host orbit");
    uint64_t count=0;
    for (int aut : stabilizers) {
        require(aut>0 && factorial8%aut==0, "invalid stabilizer");
        count+=factorial8/aut;
    }
    require(count==(1U<<28), "catalogue does not cover every labelled graph");
}

struct Root { Order vertex{}, rest{}; };
struct Scheme {
    std::vector<Root> roots;
    std::vector<std::pair<Order,Order>> splits;
};
std::array<Scheme,7> prepare_schemes() {
    std::array<Scheme,7> schemes;
    for (int t : {0,2,4,5,6}) {
        auto& scheme=schemes[t];
        Order p{0,1,2,3,4,5,6,7};
        do {
            if (!std::is_sorted(p.begin()+t,p.end())) continue;
            Root r;
            std::copy_n(p.begin(),t,r.vertex.begin());
            std::copy(p.begin()+t,p.end(),r.rest.begin());
            scheme.roots.push_back(r);
        } while (std::next_permutation(p.begin(),p.end()));
        for (int m=0; m<(1<<(8-t)); ++m) if (__builtin_popcount(unsigned(m))==(8-t)/2) {
            Order a{},b{}; int na=0,nb=0;
            for (int i=0; i<8-t; ++i) {
                if ((m>>i)&1) a[na++]=i;
                else b[nb++]=i;
            }
            scheme.splits.emplace_back(a,b);
        }
    }
    return schemes;
}

Quad gram(const Adj& adj, const Data& data, const std::array<Scheme,7>& schemes) {
    Quad total;
    for (int t : {0,2,4,6}) {
        int q=(8-t)/2;
        for (const auto& r : schemes[t].roots) {
            int root=0;
            for (int j=1; j<t; ++j) for (int i=0; i<j; ++i)
                root|=adj[r.vertex[i]][r.vertex[j]]<<(pairs(j)+i);
            int id=data.index[t][root];
            if (id<0) continue;
            auto code=[&](const Order& tail) {
                int e=0,k=0;
                for (int j=0; j<q; ++j) {
                    int v=r.rest[tail[j]];
                    for (int i=0; i<t; ++i) e|=adj[r.vertex[i]][v]<<k++;
                    for (int i=0; i<j; ++i) e|=adj[r.rest[tail[i]]][v]<<k++;
                }
                return e;
            };
            for (const auto& split : schemes[t].splits) {
                int a=code(split.first), b=code(split.second);
                const auto& block=data.blocks[id];
                total+=block.weighted_gram[block.flag[a]*block.n+block.flag[b]];
            }
        }
    }
    return total;
}
int main(int argc,char** argv) {
    require(argc==6,"expected five paths");
    auto hosts=read_hosts(argv[1]);verify_catalogue(hosts);
    auto schemes=prepare_schemes();
    auto one=read_data(argv[2],false),two=read_data(argv[3],true);
    require((one.unit%(Big(1)<<42))==0,"wrong five-point unit");
    std::cerr<<"Verified catalogue, both factorizations and multiplier signs.\n";
    std::vector<Big> first(hosts.size());std::vector<Quad> second(hosts.size());
    #pragma omp parallel for schedule(dynamic,4)
    for(size_t idx=0;idx<hosts.size();idx++) {
        Adj a{};
        for(int j=1;j<8;j++)for(int i=0;i<j;i++)
            a[i][j]=a[j][i]=(hosts[idx].mask>>edge(i,j))&1;
        int h=0,f=0;
        for(int s=0;s<256;s++){
            int n=__builtin_popcount(unsigned(s));if(n!=5&&n!=6)continue;
            int counts[6]={};
            for(int i=0;i<8;i++)if(s>>i&1){
                int d=0;
                for(int j=0;j<8;j++)if(s>>j&1)d+=a[i][j];
                counts[d]++;
            }
            if(counts[0]==n-5&&counts[1]==2&&counts[2]==2&&counts[4]==1){
                if(n==5)h++;else f++;
            }
        }
        std::vector<int> small(one.extras.size()),big(two.extras.size());
        for(int t:{4,5})for(const auto& r:schemes[t].roots){
            auto &x=r.vertex;auto &y=r.rest;
            int code=t==4?0:64;
            for(int i=0;i<t;i++)for(int j=0;j<i;j++)code+=a[x[i]][x[j]]<<edge(i,j);
            if(one.selections[code].empty()&&two.selections[code].empty())continue;
            int e=0;uint32_t obs=0;
            for(int i=0;i<8-t;i++){
                for(int j=0;j<i;j++)e+=a[y[i]][y[j]];
                unsigned w=0;
                for(int j=0;j<t;j++)w|=a[y[i]][x[j]]<<j;
                obs|=1u<<w;
            }
            auto add=[&](const Data& cert,std::vector<int>& counts){
                for(auto [i,mask,s]:cert.selections[code])if((mask&obs)==obs) {
                    if(t==4)counts[i]+=e==1?-53:72;
                    else {
                        const int D=s*(s+1),slope=3*D-2*s-2*(s+1);
                        counts[i]+=3*D*(e==0)-3*(s-1)*(s+1)-3*(s+1)+6+e*slope;
                    }
                }
            };
            add(one,small);add(two,big);
        }
        Quad s=gram(a,one,schemes),v=gram(a,two,schemes);
        require(s.b==0,"nonrational five-vertex contribution");
        Big p=0;Quad q;
        for(size_t k=0;k<small.size();k++)if(small[k])p+=small[k]*one.extras[k].a;
        for(size_t k=0;k<big.size();k++)if(big[k])q+=two.extras[k]*big[k];
        first[idx]=(201600-15000*h-22500*f)*one.unit-840000*s.a-4*(one.unit>>42)*p;
        v+=q*two.scale*two.scale;
        second[idx]=Quad{(-1568-75*f)*two.unit,560*two.unit}-v*2100;
    }
    std::ofstream out1(argv[4]),out2(argv[5]);
    int n1=0,n2=0;
    for(size_t k=0;k<hosts.size();k++){
        Big p=first[k];Quad q=second[k];
        if(p==0)n1++;else require(p*50000>840000*one.unit,"five-vertex slack");
        if(q.a==0&&q.b==0)n2++;else require((q*1000000-Quad{2100*two.unit,0}).positive(),"six-vertex slack");
        out1<<hosts[k].g6<<' '<<p.get_str()<<'\n';
        out2<<hosts[k].g6<<' '<<q.a.get_str()<<' '<<q.b.get_str()<<'\n';
    }
    require(n1==83&&n2==236,"unexpected support sizes");
    std::cout<<"Independent weighted sums passed, with 83 and 236 zero rows.\n";
}
