// Enumerate seven-vertex extensions and evaluate their exact flag inequalities.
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

using Mask = std::uint64_t;
using Int = __int128_t;
using Set = std::vector<int>;
constexpr Mask all_triples = (Mask(1) << 35) - 1;
constexpr Int infinity = Int(1) << 126;
int pop(Mask x) { return __builtin_popcountll(x); }
int pair_id(int a, int b) { if (a>b) std::swap(a,b); return b*(b-1)/2+a; }
int triple_id(int a,int b,int c) {
    if (a>b) std::swap(a,b);
    if (b>c) std::swap(b,c);
    if (a>b) std::swap(a,b);
    return c*(c-1)*(c-2)/6+b*(b-1)/2+a;
}
Mask triple(int a,int b,int c) { return Mask(1)<<triple_id(a,b,c); }
Set members(int mask,int n) {
    Set out;
    for (int i=0;i<n;++i) if ((mask>>i)&1) out.push_back(i);
    return out;
}
Mask inside(const Set& s) {
    Mask out=0;
    for (int i:s) for (int j:s) for (int k:s) if (i<j && j<k) out|=triple(i,j,k);
    return out;
}
unsigned pack(Mask h, Mask positions) {
#ifdef __BMI2__
    return unsigned(_pext_u64(h,positions));
#else
    unsigned code=0, bit=1;
    while (positions) {
        Mask b=positions & -positions;
        if (h&b) code|=bit;
        bit<<=1;
        positions-=b;
    }
    return code;
#endif
}
Int read_int(std::istream& f) {
    std::string s;
    if (!(f>>s) || s.empty()) throw std::runtime_error("incomplete integer table");
    bool neg = s.front()=='-';
    Int v=0;
    for (size_t i=neg;i<s.size();++i) {
        if (s[i]<'0' || s[i]>'9') throw std::runtime_error("invalid integer");
        v=10*v+(s[i]-'0');
    }
    return neg ? -v:v;
}
std::string dec(Int x) {
    if (x<0) return "-"+dec(-x);
    std::string s;
    do { s.push_back(char('0'+x%10)); x/=10; } while(x);
    std::reverse(s.begin(),s.end());
    return s;
}

struct Split { int l, r, left_position, right_position; Mask root; };
struct Five { int x,y; Set core; std::array<Mask,5> marked_edges; };
struct Check {
    std::vector<int> rep, ecount;
    std::vector<Int> slack;
    std::vector<std::int32_t> transport;
    std::vector<std::array<int,6>> permutations;
    std::vector<std::uint16_t> links;
    int f5[1024], mark[1024][5], f1[4][16], f3[32][1024];
    Int gram1[8][8], gram3[2][74][74], gram5[34][11][11], weights[90];
    std::array<Mask,7> star{};
    std::vector<Mask> fours, fives;
    std::vector<Split> one_plans, three_plans;
    std::vector<Five> five_plans;
    Check(const char* text,const char* binary) {
        std::ifstream f(text);
        int n; f>>n;
        if(n!=1527) throw std::runtime_error("unexpected root count");
        for(int i=0;i<n;++i) {
            int h; f>>h; rep.push_back(h); ecount.push_back(pop(h)); slack.push_back(read_int(f));
        }
        int canon3[512];
        for(auto& i:canon3) f>>i;
        for(auto& i:f5) f>>i;
        for(auto& row:mark) for(auto& i:row) f>>i;
        for(auto& row:gram1) for(auto& i:row) i=1296*read_int(f);
        for(auto& block:gram3) for(auto& row:block) for(auto& i:row) i=864*read_int(f);
        for(auto& block:gram5) for(auto& row:block) for(auto& i:row) i=4320*read_int(f);
        for(auto& i:weights) i=96*read_int(f);
        transport.resize(1<<20);
        std::ifstream data(binary,std::ios::binary);
        if(!data.read(reinterpret_cast<char*>(transport.data()),transport.size()*sizeof(transport[0])))
            throw std::runtime_error("incomplete permutation map");
        prepare_flags(canon3);
        prepare_links();
    }
    void prepare_flags(const int* canon3) {
        int id4[128]{}, id5[128]{};
        for(int s=0;s<128;++s) {
            auto v=members(s,7);
            if(v.size()==4) { id4[s]=int(fours.size()); fours.push_back(inside(v)); }
            if(v.size()==5) { id5[s]=int(fives.size()); fives.push_back(inside(v)); }
        }
        for(int a=0;a<7;++a) star[a]=all_triples^inside(members(127^(1<<a),7));
        for(int a=0;a<4;++a) {
            Mask opposite=inside(members(15^(1<<a),4));
            for(int h=0;h<16;++h) f1[a][h]=pop(h&(15^opposite))+4*bool(h&opposite);
        }
        for(int r=0;r<32;++r) if(pop(r)==3) {
            auto roots=members(r,5), tail=members(31^r,5);
            for(int h=0;h<1024;++h) {
                int s=0,k=0;
                for(int x:tail) for(int j=0;j<3;++j) for(int i=0;i<j;++i)
                    s|=int(bool(h&triple(roots[i],roots[j],x)))<<k++;
                for(int a:roots) s|=int(bool(h&triple(a,tail[0],tail[1])))<<k++;
                f3[r][h]=canon3[s];
            }
        }
        for(int root=0;root<128;++root) {
            auto v=members(root,7), outside=members(127^root,7);
            if(v.size()==5) {
                Five plan{outside[0],outside[1],v,{}};
                for(int i=0;i<5;++i) plan.marked_edges[i]=triple(v[i],plan.x,plan.y);
                if(id5[root]!=int(five_plans.size())) throw std::runtime_error("five-set order");
                five_plans.push_back(plan);
            }
            if(v.size()!=1 && v.size()!=3) continue;
            int rest=127^root;
            for(int l=rest;l;l=(l-1)&rest) {
                if(!(l & (rest & -rest)) || 2*pop(l)!=pop(rest)) continue;
                int left=root|l, right=root|(rest^l);
                int lp=pack(root,left),rp=pack(root,right);
                if(v.size()==1)
                    one_plans.push_back({id4[left],id4[right],__builtin_ctz(lp),__builtin_ctz(rp),0});
                else three_plans.push_back({id5[left],id5[right],lp,rp,inside(v)});
            }
        }
        if(one_plans.size()!=70 || three_plans.size()!=105 || five_plans.size()!=21)
            throw std::runtime_error("wrong number of flag partitions");
    }
    void prepare_links() {
        std::array<int,6> p{0,1,2,3,4,5};
        do { permutations.push_back(p); } while(std::next_permutation(p.begin(),p.end()));
        links.resize(720*32768);
        for(int k=0;k<720;++k) {
            const auto& perm=permutations[k];
            int target[15];
            for(int j=0;j<6;++j) for(int i=0;i<j;++i)
                target[pair_id(perm[i],perm[j])]=pair_id(i,j);
            auto ptr=links.data()+k*32768;
            for(int h=1;h<32768;++h) ptr[h]=ptr[h&(h-1)] | (1<<target[__builtin_ctz(h)]);
        }
    }
    std::vector<int> stabilizer(int h) const {
        std::vector<int> aut;
        for(int k=0;k<720;++k) {
            const auto& p=permutations[k]; Mask m=0;
            for(int a=0;a<6;++a) for(int b=a+1;b<6;++b) for(int c=b+1;c<6;++c)
                if(h&triple(p[a],p[b],p[c])) m|=triple(a,b,c);
            if(m==Mask(h)) aut.push_back(k);
        }
        return aut;
    }
    Int evaluate(Mask h,const std::array<int,7>& ids,bool& tetra) const {
        std::array<int,35> four;
        std::array<int,21> five;
        tetra=false;
        for(int i=0;i<35;++i) { four[i]=pack(h,fours[i]); tetra|=four[i]==15; }
        for(int i=0;i<21;++i) five[i]=pack(h,fives[i]);
        Int ans=0;
        for(int i:ids) ans+=slack[i];
        for(const auto& s:one_plans)
            ans-=gram1[f1[s.left_position][four[s.l]]][f1[s.right_position][four[s.r]]];
        for(const auto& s:three_plans)
            ans-=gram3[bool(h&s.root)][f3[s.left_position][five[s.l]]][f3[s.right_position][five[s.r]]];
        for(int i=0;i<21;++i) {
            const auto& f=five_plans[i];
            int code=five[i], m=pop(code);
            int l=ecount[ids[f.y]]-m, r=ecount[ids[f.x]]-m;
            ans-=gram5[f5[code]][l][r];
            for(int k=0;k<5;++k) ans-=weights[mark[code][k]]*((h&f.marked_edges[k])?4:-5);
        }
        return ans;
    }
};

struct Result {
    long long hosts=0,tight=0,with_tet=0,tight_tet=0,negative=0;
    Int positive=infinity,tet_min=infinity;
    void record(Int s,bool tet) {
        ++hosts; tight+=s==0; negative+=s<0; with_tet+=tet; tight_tet+=tet && s==0;
        if(s>0) positive=std::min(positive,s);
        if(tet) tet_min=std::min(tet_min,s);
    }
    void merge(const Result& b) {
        hosts+=b.hosts; tight+=b.tight; with_tet+=b.with_tet; tight_tet+=b.tight_tet;
        negative+=b.negative; positive=std::min(positive,b.positive); tet_min=std::min(tet_min,b.tet_min);
    }
};

int main(int argc,char** argv) {
    if(argc!=3 && argc!=4) return 2;
    const bool all=argc==4;
    Check c(argv[1],argv[2]);
    std::vector<Result> results(c.rep.size());
    #pragma omp parallel for schedule(dynamic,4)
    for(int r=0;r<int(c.rep.size());++r) {
        std::vector<std::uint16_t> least(32768);
        std::iota(least.begin(),least.end(),0);
        if(!all) for(int p:c.stabilizer(c.rep[r]))
            for(int l=0;l<32768;++l) least[l]=std::min(least[l],c.links[p*32768+l]);
        for(int l=0;l<32768;++l) {
            if(!all && least[l]!=l) continue;
            Mask h=(Mask(l)<<20)|c.rep[r];
            std::array<int,7> ids; ids[6]=r;
            bool keep=true;
            for(int v=0;v<6;++v) {
                int trans=c.transport[pack(h,all_triples^c.star[v])];
                if(trans<0 || (!all && trans/720<r)) { keep=false; break; }
                ids[v]=trans/720;
                if(!all && ids[v]==r) {
                    int moved=c.links[(trans%720)*32768+pack(h,c.star[v])];
                    if(least[moved]<l) { keep=false; break; }
                }
            }
            if(keep) {
                bool tet;
                Int slack=c.evaluate(h,ids,tet);
                results[r].record(slack,tet);
            }
        }
    }
    Result out;
    for(auto& s:results) out.merge(s);
    std::cout<<"{\"hosts\":"<<out.hosts<<",\"tight\":"<<out.tight
             <<",\"with_K4\":"<<out.with_tet<<",\"tight_with_K4\":"<<out.tight_tet
             <<",\"negative\":"<<out.negative<<",\"minimum_positive\":"<<dec(out.positive)
             <<",\"minimum_with_K4\":"<<dec(out.tet_min)<<"}\n";
}
