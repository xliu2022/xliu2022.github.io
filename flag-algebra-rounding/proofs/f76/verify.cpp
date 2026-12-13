// Independent exact check of the quadratic-field eight-vertex certificate for GI-06-76.
#include <algorithm>
#include <array>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Big = boost::multiprecision::cpp_int;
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
// Represents a + b sqrt(10), using unbounded integer coefficients.
struct Quad {
    Big a, b;
    Quad& operator+=(const Quad& v) { a+=v.a; b+=v.b; return *this; }
    bool zero() const { return a==0 && b==0; }
};
Quad operator-(const Quad& x, const Quad& y) { return {x.a-y.a, x.b-y.b}; }
Quad operator*(const Quad& x, int k) { return {k*x.a, k*x.b}; }
Quad times_basis(const Quad& x, int a, int b) {
    return {a*x.a + 10*b*x.b, b*x.a + a*x.b};
}
int sign(const Quad& v) {
    if (v.a>=0 && v.b>=0) return v.zero()?0:1;
    if (v.a<=0 && v.b<=0) return -1;
    Big delta = v.a*v.a-10*v.b*v.b;
    return v.a>0 ? (delta>0 ? 1 : -1) : (delta<0 ? 1 : -1);
}
std::ostream& operator<<(std::ostream& os, const Quad& v) { return os<<v.a<<" "<<v.b; }
struct BasisEntry {int column, a, b;};

struct Block {
    int t, n;
    std::vector<int> flag;
    std::vector<Quad> weighted_gram;
};
struct Data {
    std::vector<Block> blocks;
    std::array<std::vector<int>,7> index;
    Big unit;
};

Data read_data(const char* path) {
    std::ifstream input(path);
    Data data;
    int block_count = number<int>(input), bits = number<int>(input);
    int basis_den = number<int>(input);
    Big correction_den = number<Big>(input);
    require(block_count == 169 && bits > 0 && bits <= 55 && basis_den > 0 && correction_den > 0,
            "invalid scaling");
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

        std::vector<std::vector<BasisEntry>> E(n);
        for (int i=0; i<n; ++i) for (int j=0; j<d; ++j) {
            int a=number<int>(input), b=number<int>(input);
            require(a>=-1000000 && a<=1000000 && b>=-1000000 && b<=1000000, "basis range");
            if (a || b) E[i].push_back({j,a,b});
        }
        std::vector<int64_t> L(d*d);
        for (auto& v : L) {
            v = number<int64_t>(input);
            require(v>=-(int64_t(1)<<55) && v<=(int64_t(1)<<55), "factor exceeds dot product bound");
        }
        int nc = number<int>(input);
        require(nc>=0 && nc<=d*(d+1)/2, "invalid number of corrections");
        std::set<std::pair<int,int>> seen;
        std::vector<Quad> H(d*d);
        for (int v=0; v<nc; ++v) {
            int i=number<int>(input), j=number<int>(input);
            Quad x{number<Big>(input),number<Big>(input)};
            require(i>=0 && i<=j && j<d && seen.emplace(i,j).second, "invalid correction");
            H[i*d+j]=H[j*d+i]=x;
        }
        Big reserve = correction_den * reserve_units;
        for (int i=0; i<d; ++i) {
            H[i*d+i].a += reserve;
            Quad sum{};
            for (int j=0; j<d; ++j) if (i!=j) sum += H[i*d+j]*sign(H[i*d+j]);
            require(sign(H[i*d+i]-sum)>0, "positive diagonal reserve exhausted");
        }
        // The reserve plus corrections is positive definite by strict diagonal dominance.
        // Adding correction_den * L L^T and applying E preserves semidefiniteness.
        for (int i=0; i<d; ++i) for (int j=0; j<=i; ++j) {
            __int128 dot=0; // absolute sum <= 272 * 2^110 < 2^119.
            for (int a=0; a<d; ++a) dot += __int128(L[i*d+a])*L[j*d+a];
            H[i*d+j].a += correction_den*Big(dot);
            H[j*d+i] = H[i*d+j];
        }
        std::vector<Quad> product(n*d);
        for (int i=0; i<n; ++i) for (auto [k,a,b] : E[i])
            for (int j=0; j<d; ++j) product[i*d+j] += times_basis(H[k*d+j],a,b);
        int qfac = 1;
        for (int j=2; j<=q; ++j) qfac*=j;
        for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
            Quad value{};
            for (auto [k,a,b] : E[j]) value += times_basis(product[i*d+k],a,b);
            block.weighted_gram[i*n+j] = block.weighted_gram[j*n+i] = value*(qfac*qfac);
        }
        data.blocks.push_back(std::move(block));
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
    for (int t : {0,2,4,6}) {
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

Quad slack(const Host& host, const Data& data, const std::array<Scheme,7>& schemes) {
    Adj adj{};
    for (int j=1; j<8; ++j) for (int i=0; i<j; ++i)
        adj[i][j]=adj[j][i]=(host.mask>>(pairs(j)+i))&1;
    int good=0;
    for (unsigned subset=0; subset<256; ++subset) if (__builtin_popcount(subset)==6) {
        std::array<int,6> degrees{};
        int k=0;
        for (int i=0; i<8; ++i) if ((subset>>i)&1U) {
            for (int j=0; j<8; ++j) if ((subset>>j)&1U) degrees[k]+=adj[i][j];
            ++k;
        }
        std::sort(degrees.begin(),degrees.end());
        // Removing the isolate and the degree-four vertex leaves a four-cycle.
        good += degrees==std::array<int,6>{0,3,3,3,3,4};
    }
    Quad total{};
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
    Quad target{(-280*28-243*good)*data.unit,2800*data.unit};
    return target-total*6804;
}

// Recognize two disjoint complete tripartite graphs, allowing empty parts.
bool in_template(uint32_t graph) {
    std::array<unsigned,8> adj{};
    for (int j=1; j<8; ++j) for (int i=0; i<j; ++i)
        if (graph & (1U<<edge(i,j))) {adj[i]|=1U<<j; adj[j]|=1U<<i;}
    int nontrivial=0;
    bool isolates=false;
    unsigned unseen=255;
    while (unseen) {
        unsigned first=unseen & -unseen, component=first, frontier=first;
        while (frontier) {
            unsigned adjacent=0;
            for (int i=0; i<8; ++i) if (frontier&(1U<<i)) adjacent|=adj[i];
            frontier=adjacent & ~component;
            component|=frontier;
        }
        unseen&=~component;
        if (component==first) {isolates=true; continue;}
        ++nontrivial;
        unsigned remaining=component;
        int parts=0;
        while (remaining) {
            unsigned side=component & ~adj[__builtin_ctz(remaining)];
            if (++parts>3 || (side & ~remaining)) return false;
            for (int i=0; i<8; ++i)
                if ((side & (1U<<i)) && adj[i]!=(component & ~side)) return false;
            remaining&=~side;
        }
    }
    return nontrivial+int(isolates)<=2;
}

int main(int argc, char** argv) {
    try {
        require(argc==3 || argc==4, "arguments: certificate-input catalogue [output-slacks]");
        const auto data=read_data(argv[1]);
        const auto hosts=read_hosts(argv[2]);
        verify_catalogue(hosts);
        const auto schemes=prepare_schemes();
        std::vector<Quad> slacks(hosts.size());
        #pragma omp parallel for schedule(dynamic,16)
        for (int h=0; h<int(hosts.size()); ++h) slacks[h]=slack(hosts[h],data,schemes);
        int tight=0;
        Quad min_positive{};
        for (size_t h=0; h<slacks.size(); ++h) {
            const auto& s=slacks[h];
            require(s.zero()==in_template(hosts[h].mask), "equality support differs");
            require(sign(s)>=0, "negative host slack");
            tight+=s.zero();
            if (sign(s)>0 && (min_positive.zero() || sign(s-min_positive)<0)) min_positive=s;
        }
        require(tight==53, "unexpected equality count");
        if (argc==4) {
            std::ofstream out(argv[3]);
            for (size_t i=0; i<hosts.size(); ++i) out<<hosts[i].g6<<" "<<slacks[i]<<"\n";
            require(bool(out), "could not write host slacks");
        }
        std::cout<<"blocks "<<data.blocks.size()<<"\nhosts "<<hosts.size()
                 <<"\nlabelled_graphs "<<(1U<<28)<<"\ntight "<<tight<<"\nstrict "<<hosts.size()-tight
                 <<"\nminimum_positive_numerator "<<min_positive
                 <<"\nslack_denominator "<<6804*data.unit<<"\nupper (-280+100*sqrt(10))/243\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"Verification failed: "<<e.what()<<"\n";
        return 1;
    }
}
